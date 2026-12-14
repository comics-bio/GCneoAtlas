# Biological logic | RNA editing | S1 Event and transcript interpretation
# Publish the site-to-transcript associations, selection audit, gene-level
# localization and QC together.
# Verify that every accepted mapping retains its source site.
# Localization describes the parent gene and does not establish presentation of the
# edited peptide.

"""Validate and publish the stable, hash-free Editing S1 output package."""

from __future__ import annotations

import csv
import json
import os
import platform
import shutil
import time
import traceback
import uuid
from datetime import datetime, timezone
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S1"
CONTENT_DIGEST_STATUS = "not_computed"
EVENT_TRANSCRIPT_COLUMNS = (
    "source_id",
    "editing_site_id",
    "event_id",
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
    "cds_position_1based",
    "hgvsc",
    "hgvsp",
    "protein_change",
    "changed_aa_position_1based",
    "wt_aa",
    "mutant_aa",
    "reading_frame",
    "cds_codon_position_0based",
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
    "academic_id",
    "genomic_ref",
    "genomic_alt",
    "transcript_ref",
    "transcript_alt",
)
TRANSCRIPT_AUDIT_COLUMNS = (
    "source_id",
    "event_id",
    "editing_site_id",
    "transcript_id_source",
    "transcript_id",
    "transcript_selection",
    "hgvsc",
    "hgvsp",
    "protein_change",
    "strand",
    "editing_direction_status",
    "transcript_consequence",
    "n_expression_evaluable",
    "n_expression_tpm_resolved",
    "n_expression_positive",
    "expression_threshold_tpm",
    "recurrently_expressed_transcript",
    "qc_status",
    "qc_reason",
)
EVENT_SITE_MAP_COLUMNS = (
    "source_id",
    "editing_site_id",
    "event_id",
    "transcript_id",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)
MODEL_AUDIT_COLUMNS = (
    "source_id",
    "transcript_id",
    "gene_id",
    "gene_symbol",
    "chromosome",
    "strand",
    "cds_length_nt",
    "cds_segment_count",
    "coordinate_rule",
    "cds_segments_1based_closed",
    "cds_fetch_intervals_0based_half_open",
    "sequence_order_rule",
    "reference_protein_id",
    "reference_protein_fasta",
    "wt_reference_translation_status",
    "transcript_model_status",
)
EVENT_LOCATION_COLUMNS = (
    "source_id",
    "editing_site_id",
    "event_id",
    "gene_id",
    "gene_symbol",
    "uniprot_accession",
    "protein_name",
    "localization_term",
    "annotation_source",
    "annotation_version",
    "annotation_evidence",
    "annotation_scope",
    "retrieval_date",
    "subcellular_location_status",
)
TABLE_COLUMNS = {
    "event_transcript": EVENT_TRANSCRIPT_COLUMNS,
    "transcript_audit": TRANSCRIPT_AUDIT_COLUMNS,
    "event_site_map": EVENT_SITE_MAP_COLUMNS,
    "s1_qc": QC_COLUMNS,
    "transcript_model_audit": MODEL_AUDIT_COLUMNS,
    "event_subcellular_location": EVENT_LOCATION_COLUMNS,
}
TABLE_PRIMARY_KEYS = {
    "event_transcript": ("source_id", "event_id", "transcript_id"),
    "transcript_audit": (
        "source_id",
        "event_id",
        "transcript_id_source",
        "transcript_id",
        "transcript_selection",
    ),
    "event_site_map": (
        "source_id",
        "editing_site_id",
        "event_id",
        "transcript_id",
    ),
    "s1_qc": ("source_id", "stage_id", "check_id"),
    "transcript_model_audit": ("source_id", "transcript_id"),
    "event_subcellular_location": (
        "source_id",
        "event_id",
        "gene_symbol",
        "uniprot_accession",
        "localization_term",
        "annotation_source",
        "annotation_version",
    ),
}
MANIFEST_COLUMNS = (
    "run_id",
    "source_id",
    "stage_id",
    "artifact_id",
    "artifact_path",
    "file_size_bytes",
    "row_count",
    "sha256",
)
# =============================================================================


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _ in handle)


def write_tsv_atomic(
    path: Path,
    rows: list[dict[str, object]],
    columns: tuple[str, ...] | list[str] | None = None,
) -> None:
    """Write one UTF-8/LF TSV through an adjacent temporary file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if columns is None:
        ordered: list[str] = []
        seen: set[str] = set()
        for row in rows:
            for key in row:
                if key not in seen:
                    seen.add(key)
                    ordered.append(key)
        columns = tuple(ordered)
    columns = tuple(columns)
    if not columns or len(columns) != len(set(columns)):
        raise ValueError(f"Invalid declared TSV columns: {path}")
    unknown = sorted({key for row in rows for key in row} - set(columns))
    if unknown:
        raise ValueError(f"Rows contain undeclared columns for {path}: {unknown}")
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


def validate_output_tables(
    tables: dict[str, list[dict[str, object]]],
    columns: dict[str, tuple[str, ...]],
) -> None:
    """Validate the fixed S1 schemas and primary keys in this analysis script."""
    if set(tables) != set(TABLE_COLUMNS) or set(columns) != set(TABLE_COLUMNS):
        raise ValueError("Editing S1 table universe differs from the declared outputs")
    for artifact_id, expected_columns in TABLE_COLUMNS.items():
        declared = columns[artifact_id]
        if tuple(declared) != expected_columns:
            raise ValueError(f"Editing S1 column schema mismatch: {artifact_id}")
        duplicate_columns = sorted({field for field in declared if declared.count(field) > 1})
        if duplicate_columns:
            raise ValueError(f"Duplicate Editing S1 columns for {artifact_id}: {duplicate_columns}")
        primary_fields = TABLE_PRIMARY_KEYS[artifact_id]
        if not primary_fields or not set(primary_fields) <= set(declared):
            raise ValueError(f"Editing S1 primary-key schema failure: {artifact_id}")
        seen: set[tuple[str, ...]] = set()
        for row_number, row in enumerate(tables[artifact_id], start=1):
            unknown = sorted(set(row) - set(declared))
            if unknown:
                raise ValueError(
                    f"Undeclared Editing S1 fields at {artifact_id}:{row_number}: {unknown}"
                )
            key = tuple(str(row.get(field, "")).strip() for field in primary_fields)
            if any(not value for value in key):
                raise ValueError(
                    f"Blank Editing S1 primary key at {artifact_id}:{row_number}: {key}"
                )
            if key in seen:
                raise ValueError(
                    f"Duplicate Editing S1 primary key at {artifact_id}:{row_number}: {key}"
                )
            seen.add(key)


def output_paths(stage_root: Path) -> dict[str, Path]:
    stage_root = Path(stage_root)
    return {
        "event_transcript": stage_root / "01_event_transcript_master.tsv",
        "transcript_audit": stage_root / "02_transcript_selection_audit.tsv",
        "event_site_map": stage_root / "03_event_site_map.tsv",
        "s1_qc": stage_root / "04_qc.tsv",
        "transcript_model_audit": stage_root / "05_transcript_model_audit.tsv",
        "event_subcellular_location": stage_root / "06_event_subcellular_location.tsv",
    }


def create_staging_root(stage_root: Path, run_id: str) -> Path:
    """Create a hidden sibling so failed runs cannot mix output generations."""
    stage_root = Path(stage_root).resolve()
    staging = stage_root.with_name(f".{stage_root.name}.{run_id}.staging")
    if staging.exists():
        raise FileExistsError(f"Editing S1 staging path already exists: {staging}")
    staging.mkdir(parents=True)
    return staging


def _write_json_atomic(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    try:
        temporary.write_text(
            json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def start_stage(staging_root: Path, run_id: str) -> None:
    _write_json_atomic(
        Path(staging_root) / ".running",
        {
            "run_id": run_id,
            "stage_id": STAGE_ID,
            "status": "running",
            "hostname": platform.node() or "unknown",
            "pid": os.getpid(),
            "started_at_utc": utc_now(),
        },
    )


def fail_stage(staging_root: Path, run_id: str, error: BaseException) -> None:
    staging_root = Path(staging_root)
    _write_json_atomic(
        staging_root / ".failed",
        {
            "run_id": run_id,
            "stage_id": STAGE_ID,
            "status": "failed",
            "failed_at_utc": utc_now(),
            "error_type": type(error).__name__,
            "error_message": str(error),
            "traceback": "".join(
                traceback.format_exception(type(error), error, error.__traceback__)
            ),
        },
    )
    (staging_root / ".done").unlink(missing_ok=True)
    (staging_root / ".running").unlink(missing_ok=True)


def _manifest_rows(
    project_root: Path,
    measured_paths: dict[str, Path],
    declared_paths: dict[str, Path],
    run_id: str,
) -> list[dict[str, object]]:
    project_root = Path(project_root).resolve()
    rows = []
    for artifact_id in sorted(measured_paths):
        measured = Path(measured_paths[artifact_id]).resolve()
        declared = Path(declared_paths[artifact_id]).resolve()
        if not measured.is_file():
            raise FileNotFoundError(f"Missing Editing S1 artifact: {measured}")
        artifact_path = (
            declared.relative_to(project_root).as_posix()
            if declared == project_root or project_root in declared.parents
            else str(declared)
        )
        rows.append(
            {
                "run_id": run_id,
                "source_id": SOURCE_ID,
                "stage_id": STAGE_ID,
                "artifact_id": artifact_id,
                "artifact_path": artifact_path,
                "file_size_bytes": measured.stat().st_size,
                "row_count": (count_tsv_rows(measured) if measured.suffix == ".tsv" else ""),
                "sha256": CONTENT_DIGEST_STATUS,
            }
        )
    return rows


def write_stage_evidence(
    *,
    project_root: Path,
    staging_root: Path,
    final_stage_root: Path,
    run_id: str,
    started_at_epoch: float,
    input_paths: dict[str, Path],
    staging_output_paths: dict[str, Path],
    final_output_paths: dict[str, Path],
    expected_rows: dict[str, int],
    counts: dict[str, int],
    count_flow: list[dict[str, object]],
    warnings: list[dict[str, object]],
) -> None:
    ended = time.time()
    log_root = Path(staging_root) / "logs"
    metrics = [
        {
            "run_id": run_id,
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "started_at_utc": datetime.fromtimestamp(started_at_epoch, timezone.utc).isoformat(),
            "ended_at_utc": datetime.fromtimestamp(ended, timezone.utc).isoformat(),
            "elapsed_seconds": ended - started_at_epoch,
            "hostname": platform.node() or "unknown",
            "python_version": platform.python_version(),
            "pid": os.getpid(),
            **counts,
        }
    ]
    write_tsv_atomic(log_root / "01_run_metrics.tsv", metrics)
    write_tsv_atomic(log_root / "02_record_count_flow.tsv", count_flow)
    write_tsv_atomic(log_root / "03_warnings.tsv", warnings)
    input_manifest = _manifest_rows(project_root, input_paths, input_paths, run_id)
    output_manifest = _manifest_rows(project_root, staging_output_paths, final_output_paths, run_id)
    # Compare measured TSV counts with in-memory rows before marking the stage complete.
    observed_rows = {str(row["artifact_id"]): int(row["row_count"]) for row in output_manifest}
    if observed_rows != expected_rows:
        raise ValueError("Editing S1 staged output set or row counts differ from the source tables")
    write_tsv_atomic(log_root / "04_input_manifest.tsv", input_manifest, MANIFEST_COLUMNS)
    write_tsv_atomic(log_root / "05_output_manifest.tsv", output_manifest, MANIFEST_COLUMNS)
    (log_root / "stage.log").write_text(
        f"run_id={run_id}\nstage_id={STAGE_ID}\nstatus=complete\n"
        f"elapsed_seconds={ended - started_at_epoch:.6f}\n",
        encoding="utf-8",
        newline="\n",
    )
    _write_json_atomic(
        Path(staging_root) / ".done",
        {
            "run_id": run_id,
            "stage_id": STAGE_ID,
            "status": "complete",
            "completed_at_utc": utc_now(),
            "output_manifest_sha256": CONTENT_DIGEST_STATUS,
            "blocking_qc_status": "pass",
        },
    )
    (Path(staging_root) / ".running").unlink(missing_ok=True)


def validate_staging_package(staging_root: Path) -> None:
    done = json.loads((Path(staging_root) / ".done").read_text(encoding="utf-8"))
    if (
        done.get("status") != "complete"
        or done.get("stage_id") != STAGE_ID
        or done.get("blocking_qc_status") != "pass"
        or done.get("output_manifest_sha256") != CONTENT_DIGEST_STATUS
    ):
        raise ValueError("Editing S1 staged completion marker is invalid")


def publish_staging_directory(staging_root: Path, stage_root: Path, run_id: str) -> None:
    """Replace the stable output generation only after staged validation passes."""
    staging_root = Path(staging_root).resolve()
    stage_root = Path(stage_root).resolve()
    if staging_root.parent != stage_root.parent or staging_root == stage_root:
        raise ValueError("Editing S1 staging and final roots must be distinct siblings")
    rollback = stage_root.with_name(f".{stage_root.name}.{run_id}.rollback")
    if rollback.exists():
        raise FileExistsError(f"Editing S1 rollback path already exists: {rollback}")
    moved_previous = False
    try:
        if stage_root.exists():
            os.replace(stage_root, rollback)
            moved_previous = True
        os.replace(staging_root, stage_root)
    except BaseException:
        if moved_previous and rollback.exists() and not stage_root.exists():
            os.replace(rollback, stage_root)
        raise
    if rollback.exists():
        shutil.rmtree(rollback)
