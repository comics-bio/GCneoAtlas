# Biological logic | Annotated splice junctions | S4 Reference and risk assessment
# Map every exact hit to its coding position.
# Permit another transcript only when the hit encodes the same exact junction there.
# Require an amino acid bridge or a changed hybrid codon.
# Exclude conserved edge-only contacts, competing origins, contaminants and
# unresolved assignments.

"""Position-aware exact-AA attribution for native annotated junction peptides.

Promoted from the independent reference-encoded target audit. No frozen search
library, gene whitelist, or previous candidate list participates in admission.
"""

from collections import defaultdict
import gzip
import re

import ahocorasick
import numpy as np
import pandas as pd
import pysam
from Bio import SeqIO
from Bio.Seq import Seq
from gffutils.feature import feature_from_line

# =============================================================================
# Parameters
# =============================================================================
ORIGIN_RULE = "exact_AA_all_positions_same_junction_origin_only"
OTHER_ORIGINS = (
    "same_gene_other_origin",
    "cross_gene",
    "unresolved_same_gene_origin",
    "unresolved_gene_identity",
)
POSITION_KEY = [
    "source_id",
    "event_id",
    "reconstruction_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
]
PAIR_KEY = ["event_id", "peptide_sequence"]


def junction_geometry(start1, end1, offset, protein, coordinates, chromosome, strand, genome):
    """Require an AA bridge or a changed hybrid codon at a peptide boundary."""
    if not 3 * (start1 - 1) < offset < 3 * end1:
        return "outside_target_junction"
    before, phase = divmod(offset, 3)
    if phase == 0 or (start1 <= before and end1 >= before + 2):
        return "amino_acid_bridge"
    hybrid = before + 1
    actual = protein[hybrid - 1]
    positions = coordinates[before * 3 : before * 3 + 3]
    direction = 1 if strand == "+" else -1
    donor = [int(positions[0]) + direction * i for i in range(3)]
    acceptor = [int(positions[-1]) - direction * (2 - i) for i in range(3)]
    aa = []
    for bases in [donor, acceptor]:
        nt = "".join(genome.fetch(chromosome, p - 1, p).upper() for p in bases)
        if strand == "-":
            nt = str(Seq(nt).complement())
        aa.append(str(Seq(nt).translate()))
    if start1 < hybrid <= end1 and actual != aa[0]:
        return "donor_flank_changed_hybrid_codon"
    if start1 <= hybrid < end1 and actual != aa[1]:
        return "acceptor_flank_changed_hybrid_codon"
    return "conserved_hybrid_codon_edge_only"


def transcript_origin(event, model, start1, end1, genome):
    """A carrier transcript is allowed only at the target junction position."""
    if model is None:
        return "unresolved_same_gene_origin"
    coords, protein, chromosome, strand = model
    if chromosome != event["chromosome"] or strand != event["strand"]:
        return "same_gene_other_origin"
    if np.any(coords[3 * (start1 - 1) : 3 * end1] == 0):
        return "unresolved_same_gene_origin"
    donor = event["start"] - 1 if strand == "+" else event["end"] + 1
    acceptor = event["end"] + 1 if strand == "+" else event["start"] - 1
    offsets = np.flatnonzero((coords[:-1] == donor) & (coords[1:] == acceptor)) + 1
    if not len(offsets):
        return "same_gene_other_origin"
    assert len(offsets) == 1
    geometry = junction_geometry(
        start1, end1, int(offsets[0]), protein, coords, chromosome, strand, genome
    )
    return (
        "target_origin"
        if geometry not in ["outside_target_junction", "conserved_hybrid_codon_edge_only"]
        else "same_gene_other_origin"
    )


def apply_junction_origin_gate(
    membership,
    contexts,
    gencode_fasta,
    canonical_fasta,
    additional_fasta,
    gtf,
    genome_fasta,
    contaminants_fasta,
):
    """Evaluate all occurrences admitted by cross-gene and expression filters."""
    result = membership.copy()
    selected = result.loc[result.candidate_membership_status.eq("included")].copy()
    result["junction_origin_rule"] = ORIGIN_RULE
    result["same_gene_match_policy"] = "allow_only_same_exact_junction_at_peptide_position"
    result["junction_specificity_status"] = "not_evaluated_prior_gate_excluded"
    result["junction_origin_class"] = "not_evaluated_prior_gate_excluded"
    position_columns = POSITION_KEY + ["transcript_id", "geometry_class", "target_feature_exact"]
    reference_columns = PAIR_KEY + [
        "reference_source",
        "reference_protein_id",
        "reference_gene_id",
        "reference_transcript_id",
        "match_start_aa_1based",
        "match_end_aa_1based",
        "reference_to_transcript_AA_offset",
        "origin_mapping_method",
        "origin_exact",
    ]
    pair_columns = PAIR_KEY + [
        "target_feature_exact",
        "n_target_origin_positions",
        "n_alternative_origin_positions",
        "n_unresolved_origin_positions",
        "contaminant_exact_match",
        "junction_origin_class",
        "junction_specificity_status",
    ]
    cds_columns = [
        "transcript_id",
        "reference_gene_id",
        "cds_origin_qc_status",
        "translation_policy",
    ]
    if selected.empty:
        return result, {
            "origin_positions": pd.DataFrame(columns=position_columns),
            "origin_reference_hits": pd.DataFrame(columns=reference_columns),
            "origin_peptide_summary": pd.DataFrame(columns=pair_columns),
            "origin_cds_qc": pd.DataFrame(columns=cds_columns),
        }

    # 1. Define events and candidate native models from current source tables.
    native = contexts.set_index("reconstruction_id", verify_integrity=True)
    current = native.loc[selected.reconstruction_id.unique()]
    definitions = current[
        [
            "event_id",
            "canonical_gene_id",
            "chromosome",
            "strand",
            "intron_start_1based",
            "intron_end_1based",
        ]
    ].drop_duplicates()
    assert definitions.event_id.is_unique
    events = {
        r.event_id: dict(
            gene_id=r.canonical_gene_id.split(".")[0],
            chromosome=r.chromosome,
            strand=r.strand,
            start=int(r.intron_start_1based),
            end=int(r.intron_end_1based),
        )
        for r in definitions.itertuples(index=False)
    }
    target_genes = {event["gene_id"] for event in events.values()}

    # 2. Read complete reference identities and target-gene CDS coordinates.
    gene_pattern = re.compile(
        'gene_id "(?:' + "|".join(re.escape(g) for g in sorted(target_genes)) + r')(?:\.\d+)?";'
    )
    symbols, cds = defaultdict(set), defaultdict(list)
    with gtf.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            feature_type = line.split("\t", 3)[2]
            if feature_type == "gene":
                feature = feature_from_line(line)
                symbols[feature.attributes["gene_name"][0]].add(
                    feature.attributes["gene_id"][0].split(".")[0]
                )
            elif feature_type == "CDS" and gene_pattern.search(line):
                feature = feature_from_line(line)
                cds[feature.attributes["transcript_id"][0]].append(feature)
    references = []
    for source, path in [
        ("gencode_v49_protein_coding_translation", gencode_fasta),
        ("uniprot_canonical_human", canonical_fasta),
        ("uniprot_additional_human_isoforms", additional_fasta),
    ]:
        with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as handle:
            for record in SeqIO.parse(handle, "fasta"):
                if source == "gencode_v49_protein_coding_translation":
                    fields = record.id.split("|")
                    tid, gid = fields[1], fields[2].split(".")[0]
                else:
                    tid = ""
                    match = re.search(r"(?:^| )GN=([^ ]+)", record.description)
                    ids = symbols[match.group(1)] if match else set()
                    gid = next(iter(ids)) if len(ids) == 1 else ""
                references.append((source, record.id, gid, tid, str(record.seq)))
    same_gene_refs = [r for r in references if r[3] and r[2] in target_genes]
    genome = pysam.FastaFile(str(genome_fasta))
    models, cds_rows = {}, []
    identical_origins, terminal_origins, partial_models = (
        defaultdict(list),
        defaultdict(list),
        defaultdict(list),
    )
    for _, _, gid, tid, protein in same_gene_refs:
        features = sorted(
            cds.get(tid, []),
            key=lambda f: f.start,
            reverse=bool(cds.get(tid)) and cds[tid][0].strand == "-",
        )
        status, policy = "no_CDS_coordinates", "not_evaluable"
        if features:
            strand, chromosome = features[0].strand, features[0].seqid
            coords, nt_parts = [], []
            for feature in features:
                nt = genome.fetch(chromosome, feature.start - 1, feature.end).upper()
                nt_parts.append(str(Seq(nt).reverse_complement()) if strand == "-" else nt)
                coords.extend(
                    range(feature.start, feature.end + 1)
                    if strand == "+"
                    else range(feature.end, feature.start - 1, -1)
                )
            phase = int(features[0].frame)
            tags = set(features[0].attributes.get("tag", []))
            nt, all_coords = "".join(nt_parts), np.array(coords, dtype=np.int64)
            complete_nt = nt[phase:]
            translated = str(Seq(complete_nt[: len(complete_nt) // 3 * 3]).translate()).rstrip("*")
            coords = all_coords[phase : len(all_coords) - len(complete_nt) % 3]
            policy = "standard_translation"
            if "non_ATG_start" in tags and phase == 0 and protein.startswith("M"):
                translated = "M" + translated[1:]
                policy = "annotated_non_ATG_initiator_M"
            if phase and "cds_start_NF" in tags and protein.startswith("X"):
                translated = "X" + translated
                coords = np.concatenate(
                    [np.zeros(3 - phase, dtype=np.int64), all_coords[:phase], coords]
                )
                policy += ";annotated_partial_start_X"
            if len(complete_nt) % 3 and "cds_end_NF" in tags and protein.endswith("X"):
                translated += "X"
                remainder = len(complete_nt) % 3
                coords = np.concatenate(
                    [coords, all_coords[-remainder:], np.zeros(3 - remainder, dtype=np.int64)]
                )
                policy += ";annotated_partial_end_X"
            status = (
                "CDS_translation_verified"
                if translated == protein and len(coords) >= len(protein) * 3
                else "CDS_protein_alignment_unresolved"
            )
            if status == "CDS_translation_verified":
                models[tid] = coords[: len(protein) * 3], protein, chromosome, strand
        cds_rows.append((tid, gid, status, policy))
        identical_origins[(protein, gid)].append((tid, 0))
        leading = len(protein) - len(protein.lstrip("X"))
        if leading or protein.endswith("X"):
            terminal_origins[(protein.strip("X"), gid)].append((tid, leading))
            if tid in models:
                partial_models[(gid, len(protein))].append(
                    (tid, protein, leading, len(protein.rstrip("X")))
                )

    # 3. Independently check every admitted candidate occurrence against native CDS.
    position_rows = []
    for row in selected.itertuples(index=False):
        model = native.loc[row.reconstruction_id]
        assert model.transcript_id in models, model.transcript_id
        coords, protein, chrom, strand = models[model.transcript_id]
        assert model.altered_sequence == protein, model.transcript_id
        assert (
            protein[int(row.peptide_start_aa_1based) - 1 : int(row.peptide_end_aa_1based)]
            == row.peptide_sequence
        )
        geometry = junction_geometry(
            int(row.peptide_start_aa_1based),
            int(row.peptide_end_aa_1based),
            int(model.mut_junction_offset0) - int(model.mut_cds_start0),
            protein,
            coords,
            chrom,
            strand,
            genome,
        )
        origin = transcript_origin(
            events[row.event_id],
            models[model.transcript_id],
            int(row.peptide_start_aa_1based),
            int(row.peptide_end_aa_1based),
            genome,
        )
        position_rows.append(
            [getattr(row, k) for k in POSITION_KEY]
            + [model.transcript_id, geometry, origin == "target_origin"]
        )
    positions = pd.DataFrame(position_rows, columns=position_columns)
    pairs = positions.groupby(PAIR_KEY, as_index=False).target_feature_exact.max()
    events_by_peptide = pairs.groupby("peptide_sequence").event_id.agg(list).to_dict()
    automaton = ahocorasick.Automaton()
    for peptide in events_by_peptide:
        automaton.add_word(peptide, peptide)
    automaton.make_automaton()

    # 4. Scan every position in every reference, including repeated sequences.
    origin_rows = []
    for source, accession, gid, tid, protein in references:
        tids = [(tid, 0)] if tid else identical_origins.get((protein, gid), [])
        method = "GENCODE_transcript" if tid else "full_protein_identity"
        if not tids and gid in target_genes:
            tids = terminal_origins.get((protein, gid), [])
            method = "full_resolved_sequence_identity_terminal_unknown_absent"
            if not tids:
                tids = [
                    (mtid, 0)
                    for mtid, seq, first, stop in partial_models.get((gid, len(protein)), [])
                    if protein[first:stop] == seq[first:stop]
                ]
                method = "identity_at_all_GENCODE_resolved_residues_terminal_X_only"
        if not tids:
            method = "unresolved"
        for end0, peptide in automaton.iter(protein):
            start1, end1 = end0 - len(peptide) + 2, end0 + 1
            for eid in events_by_peptide[peptide]:
                for resolved_tid, offset in tids or [("", 0)]:
                    if not gid:
                        origin = "unresolved_gene_identity"
                    elif gid != events[eid]["gene_id"]:
                        origin = "cross_gene"
                    elif not resolved_tid:
                        origin = "unresolved_same_gene_origin"
                    else:
                        origin = transcript_origin(
                            events[eid],
                            models.get(resolved_tid),
                            start1 + offset,
                            end1 + offset,
                            genome,
                        )
                    origin_rows.append(
                        (
                            eid,
                            peptide,
                            source,
                            accession,
                            gid,
                            resolved_tid,
                            start1,
                            end1,
                            offset,
                            method,
                            origin,
                        )
                    )
    origins = pd.DataFrame(origin_rows, columns=reference_columns).drop_duplicates()
    contaminant_peptides = set()
    with contaminants_fasta.open() as handle:
        for record in SeqIO.parse(handle, "fasta"):
            contaminant_peptides.update(peptide for _, peptide in automaton.iter(str(record.seq)))
    genome.close()

    # 5. Admit only target-origin peptides; unresolved origins remain exclusions.
    for name, classes in [
        ("n_target_origin_positions", ["target_origin"]),
        ("n_alternative_origin_positions", ["same_gene_other_origin", "cross_gene"]),
        (
            "n_unresolved_origin_positions",
            ["unresolved_same_gene_origin", "unresolved_gene_identity"],
        ),
    ]:
        counts = origins.loc[origins.origin_exact.isin(classes)].groupby(PAIR_KEY).size()
        pairs = pairs.merge(counts.rename(name), on=PAIR_KEY, how="left", validate="one_to_one")
        pairs[name] = pairs[name].fillna(0).astype(int)
    pairs["contaminant_exact_match"] = pairs.peptide_sequence.isin(contaminant_peptides)
    pairs["junction_origin_class"] = "target_origin_only"
    pairs.loc[
        pairs.n_target_origin_positions.eq(0) | pairs.n_unresolved_origin_positions.gt(0),
        "junction_origin_class",
    ] = "reference_origin_unresolved"
    pairs.loc[pairs.n_alternative_origin_positions.gt(0), "junction_origin_class"] = (
        "alternative_reference_origin"
    )
    pairs.loc[pairs.contaminant_exact_match, "junction_origin_class"] = "contaminant_match"
    pairs.loc[~pairs.target_feature_exact, "junction_origin_class"] = (
        "target_feature_not_discriminating"
    )
    pairs["junction_specificity_status"] = pairs.junction_origin_class.eq("target_origin_only").map(
        {True: "junction_origin_specific_exact", False: "excluded_by_junction_origin"}
    )
    decision = pairs.set_index(PAIR_KEY)
    key = pd.MultiIndex.from_frame(result[PAIR_KEY])
    evaluated = result.candidate_membership_status.eq("included")
    result.loc[evaluated, "junction_origin_class"] = decision.junction_origin_class.reindex(
        key[evaluated]
    ).to_numpy()
    result.loc[evaluated, "junction_specificity_status"] = (
        decision.junction_specificity_status.reindex(key[evaluated]).to_numpy()
    )
    rejected = evaluated & result.junction_specificity_status.eq("excluded_by_junction_origin")
    result.loc[rejected, "candidate_membership_status"] = "excluded"
    result.loc[evaluated, "candidate_membership_reason"] += (
        ";" + result.loc[evaluated, "junction_origin_class"]
    )
    assert (
        not result.loc[evaluated, ["junction_origin_class", "junction_specificity_status"]]
        .isna()
        .any()
        .any()
    )
    return result, {
        "origin_positions": positions,
        "origin_reference_hits": origins,
        "origin_peptide_summary": pairs[pair_columns],
        "origin_cds_qc": pd.DataFrame(cds_rows, columns=cds_columns),
    }
