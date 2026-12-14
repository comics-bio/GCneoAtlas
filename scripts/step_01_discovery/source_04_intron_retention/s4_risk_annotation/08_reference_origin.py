# Biological logic | Retained introns | S4 Reference and risk assessment
# Inspect every occurrence of a peptide within a matching UniProt protein.
# Exempt the match only when all occurrences map to the same retained interval.
# Use GENCODE coordinates or a verified cDNA to establish origin.
# A repeat elsewhere or an unresolved locus remains exclusionary.

"""Separate RI-source reference identities from other exact protein matches."""

import gzip
import re
from collections import defaultdict

import ahocorasick
import gffutils
import pandas as pd
from Bio import SeqIO, Align
from Bio.Seq import Seq

# =============================================================================
# Parameters: approved source-aware RI reference policy, 2026-09-23.
# =============================================================================
REFERENCE_POLICY = (
    "UniProt_canonical_additional_only_allow_same_RI_origin_exclude_other_or_unresolved_loci"
)
CDNA_ALIGNMENT_SCORES = dict(
    match_score=2, mismatch_score=-4, open_gap_score=-8, extend_gap_score=-0.5
)
AUDIT_COLUMNS = [
    "source_id",
    "event_id",
    "reconstruction_id",
    "transcript_id",
    "peptide_sequence",
    "reference_database",
    "reference_record_id",
    "reference_transcript_ids",
    "reference_gene",
    "reference_origin_status",
    "reference_hit_excludes",
    "reference_origin_evidence",
    "reference_peptide_start_aa_1based",
    "reference_peptide_end_aa_1based",
    "reference_RI_overlap_nt",
    "reference_nucleotide_accession",
]


def all_occurrences_overlap_RI(sequence, peptide, coding_coordinates, start, end):
    """Every occurrence must map to RI bases; unrelated repeats remain exclusionary."""
    offsets = [m.start() for m in re.finditer("(?=" + re.escape(peptide) + ")", sequence)]
    assert offsets
    return all(
        any(
            start <= base <= end
            for base in coding_coordinates[offset * 3 : (offset + len(peptide)) * 3]
        )
        for offset in offsets
    )


def screen_reference_origins(
    detail,
    contexts,
    gtf_path,
    gencode_path,
    canonical_path,
    additional_path,
    *,
    cdna_records=None,
    project_root=None,
):
    if detail.empty:
        return pd.DataFrame(columns=AUDIT_COLUMNS)
    genes = set(contexts.canonical_gene_id)
    pattern = re.compile('gene_id "(?:' + "|".join(re.escape(g) for g in sorted(genes)) + ')";')
    cds = defaultdict(list)
    with gtf_path.open() as handle:
        for line in handle:
            if line.startswith("#") or "\tCDS\t" not in line or not pattern.search(line):
                continue
            feature = gffutils.feature.feature_from_line(line.rstrip("\n"))
            cds[feature.attributes["transcript_id"][0]].append(feature)
    coordinates = {}
    for tid, features in cds.items():
        strand = features[0].strand
        features.sort(key=lambda f: f.start, reverse=strand == "-")
        positions = []
        for f in features:
            positions.extend(
                range(f.start, f.end + 1) if strand == "+" else range(f.end, f.start - 1, -1)
            )
        coordinates[tid] = positions[int(features[0].frame) :]

    query = set(detail.peptide_sequence)
    automaton = ahocorasick.Automaton()
    for peptide in sorted(query):
        automaton.add_word(peptide, peptide)
    automaton.make_automaton()
    peptide_contexts = defaultdict(list)
    context_index = contexts.set_index("reconstruction_id").to_dict("index")
    for rid, peptide in (
        detail[["reconstruction_id", "peptide_sequence"]]
        .drop_duplicates()
        .itertuples(index=False, name=None)
    ):
        peptide_contexts[peptide].append((rid, context_index[rid]))
    gene_sequence_models = defaultdict(list)
    # GENCODE is an isoform-coordinate annotation here, never a peptide exclusion pool.
    with gencode_path.open() as handle:
        for record in SeqIO.parse(handle, "fasta"):
            fields = record.id.split("|")
            assert len(fields) >= 7
            tid, gene = fields[1:3]
            sequence = str(record.seq).rstrip("*")
            coordinate_complete = tid in coordinates and len(coordinates[tid]) == len(sequence) * 3
            if gene in genes:
                # Partial GENCODE CDS can encode an initial X or terminal partial codon.
                # They cannot supply an RI-source coordinate exemption; UniProt remains the scan pool.
                if coordinate_complete:
                    gene_sequence_models[(fields[6], sequence)].append((gene, tid))
    # A public source cDNA can resolve the same RI locus even if its protein tail differs.
    # Require base-for-base identity for every queried codon; mismatches stay unmapped.
    cdna_maps = {}
    if cdna_records is not None:
        import json

        manifest = cdna_records.copy()
        assert not manifest.duplicated(["uniprot_accession", "nucleotide_accession"]).any()
        aligner = Align.PairwiseAligner(mode="global", **CDNA_ALIGNMENT_SCORES)
        for entry in manifest.itertuples(index=False):
            record = SeqIO.read(project_root / entry.relative_path, "embl")
            assert record.id == entry.nucleotide_accession
            features = [
                f
                for f in record.features
                if f.type == "CDS" and f.qualifiers.get("protein_id") == [entry.protein_accession]
            ]
            assert len(features) == 1
            feature = features[0]
            protein = feature.qualifiers["translation"][0]
            assert str(feature.extract(record.seq).translate(to_stop=True)) == protein
            cds_positions = list(feature.location)
            for rid, context in context_index.items():
                if context["canonical_gene_id"] != entry.gene_id:
                    continue
                candidate = context["mut_transcript_nt"]
                reference = str(record.seq).upper()
                alignment = aligner.align(candidate, reference)[0]
                base_map = {
                    b: a
                    for a, b in zip(*alignment.indices)
                    if a >= 0 and b >= 0 and candidate[a] == reference[b]
                }
                genomic = []
                for segment in json.loads(context["mut_segment_trace"]):
                    a, b = segment["start_1based"], segment["end_1based"]
                    genomic.extend(
                        range(a, b + 1) if context["strand"] == "+" else range(b, a - 1, -1)
                    )
                assert len(genomic) == len(candidate)
                start0 = int(context["mut_cds_start0"])
                end0 = start0 + len(context["altered_coding_sequence"])
                mapped = []
                for aa in range(len(protein)):
                    offsets = [
                        base_map.get(position) for position in cds_positions[aa * 3 : aa * 3 + 3]
                    ]
                    valid = all(v is not None for v in offsets) and offsets == list(
                        range(offsets[0], offsets[0] + 3)
                    )
                    valid = (
                        valid
                        and start0 <= offsets[0]
                        and offsets[-1] < end0
                        and (offsets[0] - start0) % 3 == 0
                    )
                    if valid:
                        assert (
                            str(Seq(candidate[offsets[0] : offsets[-1] + 1]).translate())
                            == protein[aa]
                        )
                    mapped.extend([genomic[v] for v in offsets] if valid else [None] * 3)
                cdna_maps[(entry.uniprot_accession, rid)] = (
                    protein,
                    mapped,
                    record.id,
                    entry.protein_accession,
                )
    rows = []
    for database, path in [
        ("UniProt_canonical", canonical_path),
        ("UniProt_additional", additional_path),
    ]:
        with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as handle:
            for record in SeqIO.parse(handle, "fasta"):
                sequence = str(record.seq).rstrip("*")
                found = {peptide for _, peptide in automaton.iter(sequence)}
                if not found:
                    continue
                match = re.search(r"(?:^| )GN=([^ ]+)", record.description)
                symbol = match.group(1) if match else "not_available"
                models = gene_sequence_models.get((symbol, sequence), [])
                for peptide in found:
                    for rid, context in peptide_contexts[peptide]:
                        accession = record.id.split("|")[1]
                        cdna = cdna_maps.get((accession, rid))
                        if cdna is not None:
                            assert cdna[0] == sequence
                        for occurrence in re.finditer("(?=" + re.escape(peptide) + ")", sequence):
                            offset = occurrence.start()
                            start, end = (
                                int(context["intron_start_1based"]),
                                int(context["intron_end_1based"]),
                            )
                            counts = [
                                sum(
                                    start <= base <= end
                                    for base in coordinates[tid][
                                        offset * 3 : (offset + len(peptide)) * 3
                                    ]
                                )
                                for gene, tid in models
                                if gene == context["canonical_gene_id"]
                            ]
                            source = (
                                bool(counts)
                                and len(counts) == len(models)
                                and all(n > 0 for n in counts)
                            )
                            status = (
                                "same_RI_region_GENCODE_CDS"
                                if source
                                else (
                                    "same_gene_other_coding_region"
                                    if counts
                                    else (
                                        "same_gene_origin_unresolved"
                                        if symbol == context["gene_symbol"]
                                        else "other_gene_or_unresolved_match"
                                    )
                                )
                            )
                            evidence = (
                                "full_protein_identity_to_GENCODE_CDS"
                                if models
                                else "no_GENCODE_full_protein_identity"
                            )
                            overlap = min(counts) if counts else 0
                            nucleotide = ""
                            if not models and cdna is not None and symbol == context["gene_symbol"]:
                                bases = cdna[1][offset * 3 : (offset + len(peptide)) * 3]
                                mapped = all(base is not None for base in bases)
                                overlap = (
                                    sum(start <= base <= end for base in bases) if mapped else 0
                                )
                                source = mapped and overlap > 0
                                status = (
                                    "same_RI_region_public_cDNA"
                                    if source
                                    else (
                                        "same_gene_other_coding_region"
                                        if mapped
                                        else "same_gene_origin_unresolved"
                                    )
                                )
                                nucleotide = cdna[2]
                                evidence = "UniProt_protein_equals_public_cDNA_CDS;queried_codons_exactly_map_to_candidate_RNA_and_GRCh38"
                            rows.append(
                                dict(
                                    source_id="RI",
                                    event_id=context["event_id"],
                                    reconstruction_id=rid,
                                    transcript_id=context["transcript_id"],
                                    peptide_sequence=peptide,
                                    reference_database=database,
                                    reference_record_id=record.id,
                                    reference_transcript_ids=";".join(
                                        sorted(tid for _, tid in models)
                                    ),
                                    reference_gene=symbol,
                                    reference_origin_status=status,
                                    reference_hit_excludes=not source,
                                    reference_origin_evidence=evidence,
                                    reference_peptide_start_aa_1based=offset + 1,
                                    reference_peptide_end_aa_1based=offset + len(peptide),
                                    reference_RI_overlap_nt=overlap,
                                    reference_nucleotide_accession=nucleotide,
                                )
                            )
    audit = pd.DataFrame(rows, columns=AUDIT_COLUMNS).sort_values(
        ["reconstruction_id", "peptide_sequence", "reference_database", "reference_record_id"]
    )
    assert not audit.duplicated(
        [
            "reconstruction_id",
            "peptide_sequence",
            "reference_database",
            "reference_record_id",
            "reference_peptide_start_aa_1based",
        ]
    ).any()
    return audit


def build_source_aware_tables(detail, audit, exact, tables_module):
    if detail.empty:
        return tables_module.build_s4_tables(detail, {}, {})
    outputs = defaultdict(list)
    for rid, group in detail.groupby("reconstruction_id", sort=True):
        matches = audit.loc[audit.reconstruction_id.eq(rid) & audit.reference_hit_excludes]
        pools = {}
        for database in ["UniProt_canonical", "UniProt_additional"]:
            pool = {}
            for peptide, rows in matches.loc[matches.reference_database.eq(database)].groupby(
                "peptide_sequence", sort=True
            ):
                records = tuple(sorted(set(rows.reference_record_id)))
                key = peptide
                pool[key] = exact.ProteinMatch(
                    len(records), tuple(sorted(set(exact._accession(r) for r in records))), records
                )
            pools[database] = pool
        built = tables_module.build_s4_tables(
            group, pools["UniProt_canonical"], pools["UniProt_additional"]
        )
        allowed_peptides = set(
            audit.loc[
                audit.reconstruction_id.eq(rid) & ~audit.reference_hit_excludes, "peptide_sequence"
            ]
        )
        for name in ["risk_annotation", "candidate_membership"]:
            frame = built[name]
            included = frame.self_risk_status.eq("no_other_UniProt_exact_match_detected")
            allowed = frame.peptide_sequence.isin(allowed_peptides) & included
            frame.loc[allowed, "self_risk_status"] = (
                "RI_source_isoform_match_allowed_no_other_exact_match"
            )
            if name == "risk_annotation":
                frame["uniprot_canonical_exact_match"] = frame.peptide_sequence.isin(
                    audit.loc[
                        audit.reconstruction_id.eq(rid)
                        & audit.reference_database.eq("UniProt_canonical"),
                        "peptide_sequence",
                    ]
                )
                frame["additional_isoform_exact_match"] = frame.peptide_sequence.isin(
                    audit.loc[
                        audit.reconstruction_id.eq(rid)
                        & audit.reference_database.eq("UniProt_additional"),
                        "peptide_sequence",
                    ]
                )
                frame["risk_reference"] = REFERENCE_POLICY
                frame.loc[allowed, "risk_annotation_result"] = (
                    "RI_source_isoform_match_allowed_no_other_exact_match"
                )
                frame.loc[allowed, "risk_annotation_evidence"] = (
                    "coordinate_verified_RI_source_reference_match_retained"
                )
            else:
                frame.loc[allowed, "candidate_membership_reason"] = (
                    "coordinate_verified_RI_source_reference_match_retained"
                )
        for name, frame in built.items():
            outputs[name].append(frame)
    combined = {name: pd.concat(frames, ignore_index=True) for name, frames in outputs.items()}
    # This legacy peptide-level view summarizes forbidden additional hits only.
    # Occurrence-specific identity and decisions are authoritative in the normalized audit.
    additional = []
    for peptide in sorted(set(detail.peptide_sequence)):
        hits = audit.loc[
            audit.peptide_sequence.eq(peptide)
            & audit.reference_database.eq("UniProt_additional")
            & audit.reference_hit_excludes
        ]
        records = sorted(set(hits.reference_record_id))
        additional.append(
            dict(
                peptide=peptide,
                peptide_length=len(peptide),
                additional_isoform_exact_match=bool(records),
                additional_isoform_match_count=len(records),
                additional_isoform_accessions=";".join(
                    sorted(set(exact._accession(r) for r in records))
                ),
                additional_isoform_record_ids=";".join(records),
                filter_effect="occurrence_specific_decision_in_reference_origin_audit",
            )
        )
    combined["additional_isoform_audit"] = pd.DataFrame(
        additional, columns=tables_module.ADDITIONAL_AUDIT_COLUMNS
    )
    combined["qc"] = (
        combined["qc"]
        .groupby(["source_id", "stage_id", "check_id", "status", "detail"], as_index=False)
        .observed_value.sum()
    )
    assert combined["qc"].status.eq("pass").all()
    return combined
