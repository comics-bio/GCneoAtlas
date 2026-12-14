#!/usr/bin/env python3
# Biological logic | SNVs and indels | S2 Sequence reconstruction
# Assemble CDS segments in transcript order from the matching genome, converting closed GTF
# intervals to zero-based half-open fetches.
# Reverse-complement negative-strand sequence and check the reconstructed model against the
# transcript and protein references before applying a variant.


"""Build GENCODE transcript/CDS models for SNV/INDEL S2.

This numbered component is private to the sequence-context stage.
"""

from __future__ import annotations


import re

import tempfile

from collections import defaultdict
from collections.abc import Callable

from dataclasses import dataclass

from pathlib import Path

from Bio.Seq import Seq

REFERENCE_ANNOTATION_VERSION = "GENCODE_v49"

GENCODE_GTF_NAME = "gencode.v49.primary_assembly.annotation.gtf"

GENCODE_PROTEIN_FASTA_NAME = "gencode.v49.pc_translations.fa"

GENCODE_GENOME_FASTA_NAME = "GRCh38.primary_assembly.genome.fa"

COORDINATE_CONVERSION_RULE = "GTF_1based_closed_to_pysam_0based_half_open"


@dataclass(frozen=True)
class CdsFeature:
    seqid: str
    start_1based: int
    end_1based: int
    strand: str
    feature_id: str


@dataclass
class TranscriptModel:
    transcript_id: str
    transcript_base: str
    transcript_name: str
    transcript_type: str
    transcript_tags: str
    transcript_mane_status: str
    gene_id: str
    gene_symbol: str
    strand: str
    exons: list[tuple[int, int]]
    cds_segments: list[tuple[int, int]]
    exon_tx_ranges: list[tuple[int, int]]
    cds_start_tx: int
    cds_end_tx: int
    sequence: str


def parse_gtf_attributes(value: str) -> dict[str, str]:
    """Parse GTF attributes without making them a sequence source."""
    return {key: val for key, val in re.findall(r'(\S+) "([^"]*)";', value)}


def mane_status_from_tags(tags: list[str]) -> str:
    """Classify MANE status from GENCODE tags."""
    if "MANE_Select" in tags:
        return "MANE_Select"
    if "MANE_Plus_Clinical" in tags:
        return "MANE_Plus_Clinical"
    return "non_MANE_or_unknown"


def gtf_closed_interval_to_fetch(start_1based: int, end_1based: int) -> tuple[int, int]:
    """Convert GTF 1-based closed coordinates to pysam 0-based half-open."""
    if start_1based < 1:
        raise ValueError(f"GTF start must be >= 1: {start_1based}")
    if end_1based < start_1based:
        raise ValueError(f"GTF end must be >= start: {start_1based}-{end_1based}")
    return start_1based - 1, end_1based


def reverse_complement_sequence(sequence: str) -> str:
    """Reverse-complement a DNA sequence with Biopython."""
    return str(Seq(sequence).reverse_complement()).upper()


def assemble_spliced_sequence(fasta, features: list[CdsFeature]) -> tuple[str, dict[str, str]]:
    """Assemble spliced sequence in transcript 5' to 3' order."""
    if not features:
        raise ValueError("No CDS/exon features provided")
    strands = {feature.strand for feature in features}
    seqids = {feature.seqid for feature in features}
    if len(strands) != 1 or not strands.issubset({"+", "-"}):
        raise ValueError(f"Features must have one valid strand: {sorted(strands)}")
    if len(seqids) != 1:
        raise ValueError(f"Features must have one seqid: {sorted(seqids)}")

    strand = next(iter(strands))
    ordered = sorted(features, key=lambda item: item.start_1based, reverse=(strand == "-"))
    chunks: list[str] = []
    fetch_intervals: list[str] = []
    gtf_intervals: list[str] = []
    for feature in ordered:
        start0, end0 = gtf_closed_interval_to_fetch(feature.start_1based, feature.end_1based)
        raw = fasta.fetch(feature.seqid, start0, end0).upper()
        chunks.append(reverse_complement_sequence(raw) if strand == "-" else raw)
        fetch_intervals.append(f"{feature.seqid}:{start0}-{end0}")
        gtf_intervals.append(f"{feature.seqid}:{feature.start_1based}-{feature.end_1based}")

    sequence_order_rule = (
        "positive_strand_transcript_5_to_3_genomic_ascending_CDS_exon"
        if strand == "+"
        else "negative_strand_transcript_5_to_3_reverse_complement_each_CDS_exon"
    )
    return "".join(chunks), {
        "strand": strand,
        "coordinate_conversion": COORDINATE_CONVERSION_RULE,
        "sequence_order_rule": sequence_order_rule,
        "gtf_intervals_1based_closed": ";".join(gtf_intervals),
        "pysam_fetch_intervals_0based_half_open": ";".join(fetch_intervals),
    }


def translate_dna_sequence(sequence: str, translation_table: int = 1) -> str:
    """Translate DNA with Bio.Seq, retaining stop symbols for audit."""
    return str(Seq(sequence).translate(table=translation_table, to_stop=False))


def load_target_protein_translations(
    protein_fasta: Path,
    transcript_bases: set[str],
) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    """Stream GENCODE protein FASTA and retain unambiguous target ENST records."""
    from Bio.SeqIO.FastaIO import SimpleFastaParser

    if not protein_fasta.is_file() or protein_fasta.stat().st_size == 0:
        raise FileNotFoundError(f"Missing GENCODE protein FASTA: {protein_fasta}")
    matches: dict[str, list[dict[str, str]]] = defaultdict(list)
    with protein_fasta.open("r", encoding="ascii") as handle:
        for title, sequence in SimpleFastaParser(handle):
            transcript_match = re.search(r"(?:^|\|)(ENST\d+)(?:\.\d+)?(?:_\d+)?(?=\||$)", title)
            if transcript_match is None:
                continue
            transcript_base = transcript_match.group(1)
            if transcript_base not in transcript_bases:
                continue
            protein_match = re.match(r"(ENSP\d+(?:\.\d+)?)", title)
            matches[transcript_base].append(
                {
                    "protein_id": protein_match.group(1) if protein_match else "",
                    "protein_sequence": sequence.strip().upper().rstrip("*"),
                    "fasta_title": title,
                }
            )
    translations: dict[str, dict[str, str]] = {}
    statuses: dict[str, str] = {}
    for transcript_base in transcript_bases:
        records = matches.get(transcript_base, [])
        unique = {(row["protein_id"], row["protein_sequence"]): row for row in records}
        if not unique:
            statuses[transcript_base] = "reference_protein_missing_for_transcript"
        elif len(unique) > 1:
            statuses[transcript_base] = "ambiguous_reference_protein_for_transcript"
        else:
            translations[transcript_base] = next(iter(unique.values()))
            statuses[transcript_base] = "reference_protein_resolved"
    return translations, statuses


def validate_wt_reference_translation(
    cds_sequence: str,
    transcript_tags: str,
    reference_protein_sequence: str,
    translation_table: int = 1,
) -> dict[str, object]:
    """Validate one assembled WT CDS against its same-release GENCODE protein."""
    tags = {tag for tag in transcript_tags.split(";") if tag}
    incomplete_tags = sorted(tags & {"cds_start_NF", "cds_end_NF"})
    translated = translate_dna_sequence(cds_sequence.upper(), translation_table)
    raw_translation = translated.rstrip("*")
    reference_protein = reference_protein_sequence.rstrip("*")
    non_atg_compatible = (
        "non_ATG_start" in tags
        and raw_translation
        and reference_protein
        and len(raw_translation) == len(reference_protein)
        and raw_translation[0] != reference_protein[0]
        and raw_translation[1:] == reference_protein[1:]
    )
    internal_stop_count = raw_translation.count("*")
    if incomplete_tags:
        status = "incomplete_cds_annotation"
    elif not cds_sequence or set(cds_sequence.upper()) - set("ACGT"):
        status = "cds_contains_non_acgt_base"
    elif len(cds_sequence) % 3:
        status = "cds_length_not_divisible_by_three"
    elif not translated:
        status = "cds_translation_failed"
    elif internal_stop_count:
        status = "internal_stop_in_wt_translation"
    elif raw_translation == reference_protein:
        status = "exact_match"
    elif non_atg_compatible:
        status = "documented_non_ATG_start_first_residue_difference"
    else:
        status = "wt_translation_mismatch_reference_protein"
    translation_rule = (
        "gencode_non_ATG_start_reference_protein_authoritative_no_sequence_rewrite"
        if non_atg_compatible
        else "standard_cds_translation_exact_match"
    )
    return {
        "wt_reference_translation_status": status,
        "assembled_wt_translation": raw_translation,
        "raw_assembled_wt_translation": raw_translation,
        "reference_protein_sequence": reference_protein,
        "reference_translation_exact_match": status == "exact_match",
        "reference_translation_compatible": status
        in {"exact_match", "documented_non_ATG_start_first_residue_difference"},
        "reference_translation_internal_stop_count": internal_stop_count,
        "incomplete_cds_tags": ";".join(incomplete_tags),
        "reference_translation_rule": translation_rule,
    }


def wt_reference_translation_is_acceptable(status: object) -> bool:
    """Admit exact or narrowly documented non-ATG-start compatibility only."""
    return str(status) in {
        "exact_match",
        "documented_non_ATG_start_first_residue_difference",
    }


def require_sequence_dependencies():
    """Import bottom-layer sequence packages at execution time."""
    missing: list[str] = []
    try:
        import gffutils
    except ModuleNotFoundError:
        gffutils = None
        missing.append("gffutils")
    try:
        import pysam
    except ModuleNotFoundError:
        pysam = None
        missing.append("pysam")
    try:
        __import__("Bio.Seq")
    except ModuleNotFoundError:
        missing.append("biopython")
    if missing:
        raise ModuleNotFoundError(
            "Missing S2 sequence dependencies: "
            + ", ".join(missing)
            + ". Install the required Python dependencies."
        )
    return gffutils, pysam


def write_filtered_gtf(
    gtf_path: Path,
    output_path: Path,
    transcript_bases: set[str],
    rescue_gene_symbols: set[str],
) -> int:
    """Write target transcript/gene features before gffutils indexing."""
    kept = 0
    with (
        gtf_path.open("r", encoding="utf-8") as source,
        output_path.open("w", encoding="utf-8", newline="") as target,
    ):
        for line in source:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] not in {"transcript", "exon", "CDS"}:
                continue
            attrs = parse_gtf_attributes(fields[8])
            transcript_base = attrs.get("transcript_id", "").split(".", 1)[0]
            gene_symbol = attrs.get("gene_name", "")
            if transcript_base not in transcript_bases and gene_symbol not in rescue_gene_symbols:
                continue
            target.write(line)
            kept += 1
    if kept == 0:
        raise ValueError("No GENCODE GTF features matched target S2 transcripts")
    return kept


def collect_transcript_features(db) -> dict[str, dict]:
    """Collect transcript, exon, and CDS features from a gffutils database."""
    features: dict[str, dict] = defaultdict(
        lambda: {
            "transcript_id": "",
            "transcript_name": "",
            "transcript_type": "",
            "transcript_tags": "",
            "transcript_mane_status": "non_MANE_or_unknown",
            "gene_id": "",
            "gene_symbol": "",
            "protein_id": "",
            "seqid": "",
            "strand": "",
            "exons": [],
            "cds": [],
        }
    )
    for feature in db.all_features():
        attrs = feature.attributes
        transcript_id = (attrs.get("transcript_id", [""]) or [""])[0]
        if not transcript_id:
            continue
        base = transcript_id.split(".", 1)[0]
        item = features[base]
        item["transcript_id"] = transcript_id
        item["gene_id"] = (attrs.get("gene_id", [""]) or [""])[0]
        item["gene_symbol"] = (attrs.get("gene_name", [""]) or [""])[0]
        item["seqid"] = feature.seqid
        item["strand"] = feature.strand
        if feature.featuretype == "transcript":
            tags = attrs.get("tag", []) or []
            item["transcript_name"] = (attrs.get("transcript_name", [""]) or [""])[0]
            item["transcript_type"] = (attrs.get("transcript_type", [""]) or [""])[0] or (
                attrs.get("transcript_biotype", [""]) or [""]
            )[0]
            item["transcript_tags"] = ";".join(tags)
            item["transcript_mane_status"] = mane_status_from_tags(tags)
        elif feature.featuretype == "exon":
            item["exons"].append((int(feature.start), int(feature.end)))
        elif feature.featuretype == "CDS":
            item["cds"].append((int(feature.start), int(feature.end)))
            protein_id = (attrs.get("protein_id", [""]) or [""])[0]
            if protein_id:
                item["protein_id"] = protein_id
    return features


def build_transcript_models_from_gencode(
    gencode_dir: Path,
    transcript_bases: set[str],
    rescue_gene_symbols: set[str],
    translation_table_resolver: Callable[[object], int],
    gtf_name: str = GENCODE_GTF_NAME,
    genome_fasta_name: str = GENCODE_GENOME_FASTA_NAME,
    protein_fasta_name: str = GENCODE_PROTEIN_FASTA_NAME,
    annotation_version: str = REFERENCE_ANNOTATION_VERSION,
) -> tuple[dict[str, TranscriptModel], dict[str, dict[str, str]]]:
    """Build only models whose assembled WT CDS matches GENCODE protein FASTA."""
    gffutils, pysam = require_sequence_dependencies()
    gtf_path = gencode_dir / gtf_name
    genome_fasta = gencode_dir / genome_fasta_name
    protein_fasta = gencode_dir / protein_fasta_name
    if not genome_fasta.is_file():
        raise FileNotFoundError(f"Missing genome FASTA for coordinate-aware S2: {genome_fasta}")
    target_proteins, protein_resolution = load_target_protein_translations(
        protein_fasta, transcript_bases
    )

    with tempfile.TemporaryDirectory(prefix="snv_indel_s2_gffutils_") as tmp_dir:
        tmp_path = Path(tmp_dir)
        filtered_gtf = tmp_path / "target_gencode_v49.gtf"
        db_path = tmp_path / "target_gencode_v49.gffutils.db"
        write_filtered_gtf(gtf_path, filtered_gtf, transcript_bases, rescue_gene_symbols)
        gffutils.create_db(
            str(filtered_gtf),
            dbfn=str(db_path),
            force=True,
            keep_order=True,
            merge_strategy="merge",
            sort_attribute_values=True,
            disable_infer_genes=True,
            disable_infer_transcripts=True,
        )
        db = gffutils.FeatureDB(str(db_path), keep_order=True)
        feature_map = collect_transcript_features(db)

        models: dict[str, TranscriptModel] = {}
        audits: dict[str, dict[str, str]] = {}
        with pysam.FastaFile(str(genome_fasta)) as fasta:
            for base, item in feature_map.items():
                exons = item["exons"]
                cds = item["cds"]
                strand = item["strand"]
                seqid = item["seqid"]
                if not exons or not cds or strand not in {"+", "-"} or not seqid:
                    continue
                exon_features = [
                    CdsFeature(seqid, start, end, strand, f"{base}|exon|{index}")
                    for index, (start, end) in enumerate(exons, start=1)
                ]
                sequence, exon_audit = assemble_spliced_sequence(fasta, exon_features)
                exons_tx_order = sorted(exons, reverse=(strand == "-"))
                genomic_to_tx = []
                exon_tx_ranges = []
                offset = 0
                for exon_start, exon_end in exons_tx_order:
                    length = exon_end - exon_start + 1
                    exon_tx_ranges.append((offset, offset + length))
                    genomic_to_tx.append((exon_start, exon_end, offset))
                    offset += length
                cds_tx: list[tuple[int, int]] = []
                for cds_start, cds_end in cds:
                    for exon_start, exon_end, exon_offset in genomic_to_tx:
                        if cds_start >= exon_start and cds_end <= exon_end:
                            if strand == "+":
                                tx_start = exon_offset + cds_start - exon_start
                                tx_end = exon_offset + cds_end - exon_start + 1
                            else:
                                tx_start = exon_offset + exon_end - cds_end
                                tx_end = exon_offset + exon_end - cds_start + 1
                            cds_tx.append((tx_start, tx_end))
                            break
                if not cds_tx:
                    continue
                cds_start_tx = min(start for start, _ in cds_tx)
                cds_end_tx = max(end for _, end in cds_tx)
                cds_sequence = "".join(sequence[start:end] for start, end in sorted(cds_tx))
                translation_table = translation_table_resolver(seqid)
                translation = translate_dna_sequence(cds_sequence, translation_table)
                protein_record = target_proteins.get(base)
                if protein_record is None:
                    validation = {
                        "wt_reference_translation_status": protein_resolution.get(
                            base, "reference_protein_missing_for_transcript"
                        ),
                        "assembled_wt_translation": translation.rstrip("*"),
                        "raw_assembled_wt_translation": translation.rstrip("*"),
                        "reference_protein_sequence": "",
                        "reference_translation_exact_match": False,
                        "reference_translation_compatible": False,
                        "reference_translation_internal_stop_count": translation.rstrip("*").count(
                            "*"
                        ),
                        "incomplete_cds_tags": "",
                        "reference_translation_rule": "not_applicable_reference_protein_missing",
                    }
                else:
                    validation = validate_wt_reference_translation(
                        cds_sequence,
                        item["transcript_tags"],
                        protein_record["protein_sequence"],
                        translation_table,
                    )
                audits[base] = {
                    "gene_id_gencode_v49": item["gene_id"],
                    "gene_name_gencode_v49": item["gene_symbol"],
                    "protein_id_gencode_v49": (
                        protein_record["protein_id"] if protein_record else item["protein_id"]
                    ),
                    "reference_annotation_version": annotation_version,
                    "reference_gtf_path": str(gtf_path),
                    "reference_fasta_path": str(genome_fasta),
                    "reference_protein_fasta_path": str(protein_fasta),
                    "sequence_source_mode": "gffutils_gtf_plus_pysam_genome_fasta",
                    "coordinate_conversion": exon_audit["coordinate_conversion"],
                    "sequence_order_rule": exon_audit["sequence_order_rule"],
                    "transcript_orientation_status": f"{strand}_strand_transcript_5_to_3",
                    "cds_exon_order": exon_audit["gtf_intervals_1based_closed"],
                    "cds_fetch_intervals_0based_half_open": exon_audit[
                        "pysam_fetch_intervals_0based_half_open"
                    ],
                    "cds_length": str(len(cds_sequence)),
                    "cds_length_mod_3": str(len(cds_sequence) % 3),
                    "translation_status": (
                        "translated_with_Bio.Seq"
                        if translation
                        else "translation_dependency_missing"
                    ),
                    "reference_translation_stop_count": (
                        str(translation.count("*")) if translation else ""
                    ),
                    "wt_reference_translation_status": str(
                        validation["wt_reference_translation_status"]
                    ),
                    "assembled_wt_translation": str(validation["assembled_wt_translation"]),
                    "raw_assembled_wt_translation": str(validation["raw_assembled_wt_translation"]),
                    "reference_protein_sequence": str(validation["reference_protein_sequence"]),
                    "reference_translation_exact_match": str(
                        validation["reference_translation_exact_match"]
                    ).lower(),
                    "reference_translation_compatible": str(
                        validation["reference_translation_compatible"]
                    ).lower(),
                    "reference_translation_internal_stop_count": str(
                        validation["reference_translation_internal_stop_count"]
                    ),
                    "incomplete_cds_tags": str(validation["incomplete_cds_tags"]),
                    "reference_translation_rule": str(validation["reference_translation_rule"]),
                }
                if not wt_reference_translation_is_acceptable(
                    validation["wt_reference_translation_status"]
                ):
                    continue
                models[base] = TranscriptModel(
                    transcript_id=item["transcript_id"],
                    transcript_base=base,
                    transcript_name=item["transcript_name"],
                    transcript_type=item["transcript_type"],
                    transcript_tags=item["transcript_tags"],
                    transcript_mane_status=item["transcript_mane_status"],
                    gene_id=item["gene_id"],
                    gene_symbol=item["gene_symbol"],
                    strand=strand,
                    exons=exons_tx_order,
                    cds_segments=sorted(cds_tx),
                    exon_tx_ranges=exon_tx_ranges,
                    cds_start_tx=cds_start_tx,
                    cds_end_tx=cds_end_tx,
                    sequence=sequence,
                )
        return models, audits


def enrich_sequence_audit(rows: list[dict], transcript_audits: dict[str, dict[str, str]]) -> None:
    """Add S2-specific reference and coordinate audit fields."""
    for row in rows:
        base = str(row.get("transcript_id_gencode_v49", "")).split(".", 1)[0]
        audit = transcript_audits.get(base, {})
        row.update(audit)
        source_gene_symbol = row.get("source_gene_symbol") or row.get("gene_symbol", "")
        canonical_gene_id = audit.get("gene_id_gencode_v49") or row.get("canonical_gene_id", "")
        canonical_gene_symbol = audit.get("gene_name_gencode_v49") or row.get(
            "canonical_gene_symbol", ""
        )
        row["source_gene_symbol"] = source_gene_symbol
        row["canonical_gene_id"] = canonical_gene_id
        row["canonical_gene_symbol"] = canonical_gene_symbol
        if canonical_gene_symbol:
            row["gene_symbol"] = canonical_gene_symbol
        row["source_hotspot_id"] = row.get("source_hotspot_id") or row.get("hotspot_id", "")
        row["canonical_hotspot_id"] = (
            f"{canonical_gene_symbol}|{row.get('protein_change', '')}"
            if canonical_gene_symbol and row.get("protein_change")
            else ""
        )
        if not audit:
            row["gene_identity_status"] = "no_gencode_model_for_transcript"
        elif canonical_gene_id:
            row["gene_identity_status"] = "transcript_gene_id_resolved"
        else:
            row["gene_identity_status"] = "resolved_transcript_missing_gene_id"
        if not canonical_gene_symbol:
            row["gene_symbol_annotation_status"] = "not_evaluable_no_canonical_symbol"
        elif source_gene_symbol == canonical_gene_symbol:
            row["gene_symbol_annotation_status"] = "source_symbol_matches_canonical_annotation"
        else:
            row["gene_symbol_annotation_status"] = "source_symbol_differs_from_canonical_annotation"
        row["variant_projection_status"] = (
            "projected_to_transcript_cds_coordinates"
            if row.get("normalized_hgvsc")
            and row.get("sequence_reconstruction_status", "").startswith("sequence_reconstructed")
            else "not_projected_or_review_required"
        )
