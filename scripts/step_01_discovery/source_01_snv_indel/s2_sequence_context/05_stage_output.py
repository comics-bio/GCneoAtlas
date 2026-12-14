# Biological logic | SNVs and indels | S2 Sequence reconstruction
# Publish successful coding contexts separately from failed projections.
# Validate the output keys and record table sizes so each primary sequence entering S3 can be
# traced to a specific transcript and variant.
# A failed reconstruction supplies no peptide sequence.

"""Validate and publish SNV/INDEL S2 tables and lightweight run evidence."""

from __future__ import annotations

import csv
import json
import os
import platform
import time
import traceback
import uuid
from datetime import datetime, timezone
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S2"
SOURCE_IDS = ("SNV", "INDEL")
MANIFEST_SOURCE_ORDER = ("INDEL", "SNV")
CONTENT_DIGEST_STATUS = "not_computed"
# =============================================================================


CONTEXT_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "variant_id",
    "genome_build",
    "transcript_symbol",
    "transcript_id",
    "context_id",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "effect_route",
    "source_hgvsc",
    "hgvsc",
    "hgvsp",
    "transcript_strand",
    "reference_bundle_id",
    "reference_annotation_version",
    "reference_genome_build",
    "reference_gtf",
    "reference_genome_fasta",
    "coordinate_system",
    "wt_coding_sequence",
    "mut_coding_sequence",
    "wt_cds_translation",
    "wt_protein_sequence",
    "mut_protein_sequence",
    "changed_region_start_aa_1based",
    "changed_region_end_aa_1based",
    "wt_reference_context_nt",
    "mut_sequence_context_nt",
    "wt_reference_protein_context_aa",
    "mut_protein_context_aa",
    "hgvsc_transcript_match_status",
    "hgvsc_ref_match_status",
    "translation_table",
    "reference_protein_id",
    "reference_protein_fasta",
    "wt_reference_translation_status",
    "reference_translation_exact_match",
    "reference_translation_compatible",
    "reference_translation_rule",
    "sequence_reconstruction_status",
    "context_selection_status",
)
EXCLUSION_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "variant_id",
    "genome_build",
    "transcript_id",
    "projection_model",
    "failed_step",
    "qc_reason",
    "source_hgvsc",
    "hgvsc",
    "hgvsp",
    "transcript_resolution_status",
    "reference_protein_id",
    "wt_reference_translation_status",
    "reference_translation_compatible",
    "reference_translation_rule",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)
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
METRIC_COLUMNS = (
    "run_id",
    "source_id",
    "stage_id",
    "started_at_utc",
    "ended_at_utc",
    "elapsed_seconds",
    "hostname",
    "python_version",
    "pid",
    "n_input",
    "n_pass",
    "n_fail",
)
COUNT_FLOW_COLUMNS = (
    "run_id",
    "source_id",
    "stage_id",
    "step_order",
    "step_id",
    "record_count",
)
WARNING_COLUMNS = (
    "run_id",
    "source_id",
    "stage_id",
    "step_id",
    "warning_code",
    "warning_message",
)

CONTEXT_KEY = (
    "source_id",
    "event_id",
    "variant_id",
    "transcript_id",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
)
EXCLUSION_KEY = (
    "source_id",
    "event_id",
    "variant_id",
    "transcript_id",
    "projection_model",
    "failed_step",
    "qc_reason",
)
QC_KEY = ("source_id", "stage_id", "check_id")


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def validate_table(
    rows: list[dict[str, object]],
    columns: tuple[str, ...],
    key_fields: tuple[str, ...],
    label: str,
) -> None:
    """Require exact row schema, nonblank keys and unique formal grain."""
    expected = set(columns)
    seen: set[tuple[str, ...]] = set()
    for row_number, row in enumerate(rows, start=2):
        unknown = set(row) - expected
        missing = expected - set(row)
        if unknown or missing:
            raise ValueError(
                f"{label} schema drift at row {row_number};"
                f"unknown={sorted(unknown)};missing={sorted(missing)}"
            )
        key = tuple(str(row[field]).strip() for field in key_fields)
        if any(not value for value in key):
            raise ValueError(f"Blank {label} key at row {row_number}: {key}")
        if key in seen:
            raise ValueError(f"Duplicate {label} key at row {row_number}: {key}")
        seen.add(key)


def write_tsv_atomic(
    path: Path,
    rows: list[dict[str, object]],
    columns: tuple[str, ...],
) -> None:
    """Atomically replace one fixed-schema UTF-8/LF TSV."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    expected = set(columns)
    for row_number, row in enumerate(rows, start=2):
        unknown = set(row) - expected
        missing = expected - set(row)
        if unknown or missing:
            raise ValueError(
                f"TSV row schema drift at {path}:{row_number};"
                f"unknown={sorted(unknown)};missing={sorted(missing)}"
            )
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


def publish_tables(
    stage_root: Path,
    contexts: list[dict[str, object]],
    exclusions: list[dict[str, object]],
    qc_rows: list[dict[str, object]],
) -> dict[str, Path]:
    """Validate and write the three stable S2 machine tables."""
    validate_table(contexts, CONTEXT_COLUMNS, CONTEXT_KEY, "S2 context")
    validate_table(exclusions, EXCLUSION_COLUMNS, EXCLUSION_KEY, "S2 exclusion")
    validate_table(qc_rows, QC_COLUMNS, QC_KEY, "S2 QC")
    outputs = {
        "sequence_context_master": stage_root / "01_sequence_context_master.tsv",
        "sequence_exclusion_audit": stage_root / "02_sequence_exclusion_audit.tsv",
        "s2_qc": stage_root / "03_qc.tsv",
    }
    write_tsv_atomic(outputs["sequence_context_master"], contexts, CONTEXT_COLUMNS)
    write_tsv_atomic(outputs["sequence_exclusion_audit"], exclusions, EXCLUSION_COLUMNS)
    write_tsv_atomic(outputs["s2_qc"], qc_rows, QC_COLUMNS)
    return outputs


def _relative_path(project_root: Path, path: Path) -> str:
    root = Path(project_root).resolve()
    resolved = Path(path).resolve()
    return (
        resolved.relative_to(root).as_posix()
        if resolved == root or root in resolved.parents
        else str(resolved)
    )


def manifest_rows(
    project_root: Path,
    artifacts: dict[str, Path],
    row_counts: dict[str, int],
    run_id: str,
) -> list[dict[str, object]]:
    """Describe declared artifacts without calculating content hashes."""
    rows: list[dict[str, object]] = []
    for source_id in MANIFEST_SOURCE_ORDER:
        for artifact_id, path in sorted(artifacts.items()):
            path = Path(path)
            if not path.is_file():
                raise FileNotFoundError(f"Missing declared artifact {artifact_id}: {path}")
            rows.append(
                {
                    "run_id": run_id,
                    "source_id": source_id,
                    "stage_id": STAGE_ID,
                    "artifact_id": artifact_id,
                    "artifact_path": _relative_path(project_root, path),
                    "file_size_bytes": path.stat().st_size,
                    "row_count": row_counts.get(artifact_id, ""),
                    "sha256": CONTENT_DIGEST_STATUS,
                }
            )
    return rows


def write_stage_evidence(
    *,
    project_root: Path,
    stage_root: Path,
    run_id: str,
    started_at_epoch: float,
    input_paths: dict[str, Path],
    input_row_counts: dict[str, int],
    output_paths: dict[str, Path],
    output_row_counts: dict[str, int],
    counts_by_source: dict[str, dict[str, int]],
) -> None:
    """Write the existing S2 log files with hash fields set to not_computed."""
    ended_at_epoch = time.time()
    log_root = Path(stage_root) / "logs"
    metrics = [
        {
            "run_id": run_id,
            "source_id": source_id,
            "stage_id": STAGE_ID,
            "started_at_utc": datetime.fromtimestamp(started_at_epoch, timezone.utc).isoformat(),
            "ended_at_utc": datetime.fromtimestamp(ended_at_epoch, timezone.utc).isoformat(),
            "elapsed_seconds": ended_at_epoch - started_at_epoch,
            "hostname": platform.node() or "unknown",
            "python_version": platform.python_version(),
            "pid": os.getpid(),
            **counts_by_source[source_id],
        }
        for source_id in MANIFEST_SOURCE_ORDER
    ]
    count_flow = [
        {
            "run_id": run_id,
            "source_id": source_id,
            "stage_id": STAGE_ID,
            "step_order": order,
            "step_id": step_id,
            "record_count": counts_by_source[source_id][count_field],
        }
        for source_id in SOURCE_IDS
        for order, (step_id, count_field) in enumerate(
            (
                ("s1_variant_event_transcript_relations", "n_input"),
                ("sequence_contexts_pass", "n_pass"),
                ("sequence_contexts_excluded", "n_fail"),
            ),
            start=1,
        )
    ]
    warnings = [
        {
            "run_id": run_id,
            "source_id": source_id,
            "stage_id": STAGE_ID,
            "step_id": "stage_complete",
            "warning_code": "none",
            "warning_message": "",
        }
        for source_id in MANIFEST_SOURCE_ORDER
    ]
    write_tsv_atomic(log_root / "01_run_metrics.tsv", metrics, METRIC_COLUMNS)
    write_tsv_atomic(log_root / "02_record_count_flow.tsv", count_flow, COUNT_FLOW_COLUMNS)
    write_tsv_atomic(log_root / "03_warnings.tsv", warnings, WARNING_COLUMNS)
    write_tsv_atomic(
        log_root / "04_input_manifest.tsv",
        manifest_rows(project_root, input_paths, input_row_counts, run_id),
        MANIFEST_COLUMNS,
    )
    write_tsv_atomic(
        log_root / "05_output_manifest.tsv",
        manifest_rows(project_root, output_paths, output_row_counts, run_id),
        MANIFEST_COLUMNS,
    )
    (log_root / "stage.log").write_text(
        f"run_id={run_id}\nstage_id={STAGE_ID}\nstatus=complete\n"
        f"elapsed_seconds={ended_at_epoch - started_at_epoch:.6f}\n",
        encoding="utf-8",
        newline="\n",
    )


def _write_json_atomic(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        temporary.write_text(
            json.dumps(payload, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def start_stage(stage_root: Path, run_id: str) -> dict[str, object]:
    """Invalidate stale completion and publish a lightweight running marker."""
    stage_root = Path(stage_root)
    stage_root.mkdir(parents=True, exist_ok=True)
    running = stage_root / ".running"
    if running.exists():
        raise RuntimeError(f"Existing running marker blocks S2: {running}")
    (stage_root / ".failed").unlink(missing_ok=True)
    (stage_root / ".done").unlink(missing_ok=True)
    state = {
        "run_id": run_id,
        "started_monotonic": time.monotonic(),
    }
    _write_json_atomic(
        running,
        {
            "run_id": run_id,
            "stage_id": STAGE_ID,
            "status": "running",
            "hostname": platform.node() or "unknown",
            "pid": os.getpid(),
            "started_at_utc": utc_now(),
        },
    )
    return state


def complete_stage(stage_root: Path, run_id: str) -> None:
    """Publish completion after all tables, logs and blocking QC pass."""
    stage_root = Path(stage_root)
    _write_json_atomic(
        stage_root / ".done",
        {
            "run_id": run_id,
            "stage_id": STAGE_ID,
            "status": "complete",
            "completed_at_utc": utc_now(),
            "output_manifest_sha256": CONTENT_DIGEST_STATUS,
            "blocking_qc_status": "pass",
        },
    )
    (stage_root / ".running").unlink(missing_ok=True)


def fail_stage(stage_root: Path, state: dict[str, object], error: BaseException) -> None:
    """Record failure and prevent a failed run from retaining completion."""
    stage_root = Path(stage_root)
    _write_json_atomic(
        stage_root / ".failed",
        {
            "run_id": state["run_id"],
            "stage_id": STAGE_ID,
            "status": "failed",
            "failed_at_utc": utc_now(),
            "error_type": type(error).__name__,
            "error_message": str(error),
            "elapsed_seconds": round(
                max(
                    0.0,
                    time.monotonic() - float(state["started_monotonic"]),
                ),
                6,
            ),
            "traceback": "".join(
                traceback.format_exception(type(error), error, error.__traceback__)
            ),
        },
    )
    (stage_root / ".done").unlink(missing_ok=True)
    (stage_root / ".running").unlink(missing_ok=True)
