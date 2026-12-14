# Biological logic | RNA editing | S2 Sequence reconstruction
# Check the context, exclusion and QC tables together before publication.
# A site may have a valid coding model and a failed model on another transcript.
# Keep their keys distinct so the failure does not erase a valid source or generate
# an extra peptide.

"""Validate and write the three stable Editing S2 TSV outputs.

S2 intentionally has no package, manifest, content hash, or completion-seal
layer. Existing legacy seal metadata is removed before any stable table is
replaced, so a failed write cannot leave an old completion marker beside a
mixed-generation output set.
"""

from __future__ import annotations

import csv
import os
import shutil
import uuid
from pathlib import Path
from typing import Mapping, Sequence

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S2"
# =============================================================================

CONTEXT_COLUMNS = (
    "source_id",
    "editing_site_id",
    "event_id",
    "context_id",
    "gene_id",
    "gene_symbol",
    "transcript_id",
    "protein_id",
    "chromosome",
    "position_1based",
    "ref",
    "alt",
    "strand",
    "editing_class",
    "editing_direction_status",
    "transcript_consequence",
    "genome_build",
    "annotation_version",
    "coordinate_system",
    "hgvsc",
    "hgvsp",
    "protein_change",
    "cds_position_1based",
    "changed_aa_position_1based",
    "wt_aa",
    "mutant_aa",
    "transcript_selection",
    "expression_status",
    "n_expression_evaluable",
    "n_expression_tpm_resolved",
    "n_expression_positive",
    "expression_threshold_tpm",
    "recurrently_expressed_transcript",
    "cohort_id",
    "n_positive",
    "n_evaluable",
    "frequency",
    "frequency_level",
    "deduplication_unit",
    "denominator_definition",
    "context_type",
    "projection_model",
    "reading_frame",
    "cds_codon_position_0based",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "wt_coding_sequence",
    "altered_coding_sequence",
    "reference_sequence",
    "altered_sequence",
    "changed_region_start_aa_1based",
    "changed_region_end_aa_1based",
    "reference_protein_id",
    "reference_protein_fasta",
    "wt_reference_translation_status",
    "cds_segments_1based_closed",
    "cds_fetch_intervals_0based_half_open",
    "sequence_order_rule",
    "context_qc_status",
    "academic_id",
    "genomic_ref",
    "genomic_alt",
    "transcript_ref",
    "transcript_alt",
)
EXCLUSION_COLUMNS = (
    "source_id",
    "editing_site_id",
    "event_id",
    "transcript_id",
    "projection_model",
    "failed_step",
    "qc_status",
    "qc_reason",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)
OUTPUT_FILENAMES = {
    "context": "01_sequence_context_master.tsv",
    "exclusion": "02_sequence_exclusion_audit.tsv",
    "qc": "03_qc.tsv",
}


def _validate_rows(
    rows: Sequence[Mapping[str, object]],
    columns: tuple[str, ...],
    key_fields: tuple[str, ...],
    label: str,
) -> None:
    if len(columns) != len(set(columns)):
        raise ValueError(f"Duplicate declared columns for {label}")
    declared = set(columns)
    seen: set[tuple[str, ...]] = set()
    for row_number, row in enumerate(rows, start=1):
        unknown = sorted(set(row) - declared)
        if unknown:
            raise ValueError(f"{label} row {row_number} contains undeclared columns: {unknown}")
        key = tuple(str(row.get(field, "")).strip() for field in key_fields)
        if any(not value for value in key):
            raise ValueError(f"Blank {label} key at row {row_number}: {key}")
        if key in seen:
            raise ValueError(f"Duplicate {label} key at row {row_number}: {key}")
        seen.add(key)


def validate_tables(
    contexts: Sequence[Mapping[str, object]],
    exclusions: Sequence[Mapping[str, object]],
    qc: Sequence[Mapping[str, object]],
) -> None:
    """Validate fixed schemas, formal grains and S2 relation closure."""
    _validate_rows(
        contexts,
        CONTEXT_COLUMNS,
        (
            "source_id",
            "event_id",
            "transcript_id",
            "context_type",
            "projection_model",
            "reading_frame",
            "orf_start_aa_1based",
            "orf_end_aa_1based",
        ),
        "sequence context",
    )
    _validate_rows(
        exclusions,
        EXCLUSION_COLUMNS,
        (
            "source_id",
            "event_id",
            "transcript_id",
            "projection_model",
            "failed_step",
            "qc_reason",
        ),
        "sequence exclusion",
    )
    _validate_rows(
        qc,
        QC_COLUMNS,
        ("source_id", "stage_id", "check_id"),
        "S2 QC",
    )
    context_ids = [str(row["context_id"]) for row in contexts]
    if len(context_ids) != len(set(context_ids)):
        raise ValueError("Editing S2 context_id is not unique")
    if any(row["source_id"] != SOURCE_ID for row in contexts):
        raise ValueError("Editing S2 context table contains a foreign source")
    if any(row["stage_id"] != STAGE_ID for row in qc):
        raise ValueError("Editing S2 QC table contains a foreign stage")
    if any(row["status"] == "fail" for row in qc):
        raise RuntimeError("Editing S2 blocking QC failed")


def write_tsv_atomic(
    path: Path,
    rows: Sequence[Mapping[str, object]],
    columns: tuple[str, ...],
) -> None:
    """Atomically replace one stable UTF-8/LF TSV without a package wrapper."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=columns,
                delimiter="\t",
                extrasaction="raise",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def _remove_legacy_stage_metadata(stage_root: Path) -> None:
    """Remove only the retired S2 packaging/seal artifacts from this directory."""
    stage_root = Path(stage_root).resolve()
    for name in (".done", ".failed", ".running"):
        candidate = (stage_root / name).resolve()
        if candidate.parent != stage_root:
            raise RuntimeError(f"Unsafe legacy marker target: {candidate}")
        candidate.unlink(missing_ok=True)
    logs = (stage_root / "logs").resolve()
    if logs.parent != stage_root:
        raise RuntimeError(f"Unsafe legacy logs target: {logs}")
    if logs.exists():
        if not logs.is_dir():
            raise RuntimeError(f"Legacy S2 logs path is not a directory: {logs}")
        shutil.rmtree(logs)


def publish_tables(
    stage_root: Path,
    contexts: Sequence[Mapping[str, object]],
    exclusions: Sequence[Mapping[str, object]],
    qc: Sequence[Mapping[str, object]],
) -> dict[str, Path]:
    """Retire stale seals, then write exactly the three stable tables."""
    validate_tables(contexts, exclusions, qc)
    stage_root = Path(stage_root)
    outputs = {key: stage_root / filename for key, filename in OUTPUT_FILENAMES.items()}
    _remove_legacy_stage_metadata(stage_root)
    write_tsv_atomic(outputs["context"], contexts, CONTEXT_COLUMNS)
    write_tsv_atomic(outputs["exclusion"], exclusions, EXCLUSION_COLUMNS)
    write_tsv_atomic(outputs["qc"], qc, QC_COLUMNS)
    return outputs
