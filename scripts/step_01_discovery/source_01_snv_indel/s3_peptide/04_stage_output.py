# Biological logic | SNVs and indels | S3 Peptide generation
# Write peptide identities separately from occurrences and event associations.
# Preserve window exclusions and the context-by-length audit so repeated sequences can be
# reconciled to all contributing positions without inflating the number of distinct peptides.

"""Write SNV/INDEL S3 tables, lightweight manifests and run markers."""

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
SOURCE_IDS = ("SNV", "INDEL")
MANIFEST_SOURCE_ORDER = ("INDEL", "SNV")
STAGE_ID = "S3"
CONTENT_DIGEST_STATUS = "not_computed"
# =============================================================================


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
    "n_input_contexts",
    "n_peptide_occurrences",
    "n_excluded_windows",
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


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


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
    """Describe declared files by path, size and row count without hashes."""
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
    """Write the established six-file S3 evidence package without hashes."""
    ended = time.time()
    log_root = Path(stage_root) / "logs"
    metrics = [
        {
            "run_id": run_id,
            "source_id": source_id,
            "stage_id": STAGE_ID,
            "started_at_utc": datetime.fromtimestamp(started_at_epoch, timezone.utc).isoformat(),
            "ended_at_utc": datetime.fromtimestamp(ended, timezone.utc).isoformat(),
            "elapsed_seconds": ended - started_at_epoch,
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
                ("sequence_contexts", "n_input_contexts"),
                ("peptide_occurrences", "n_peptide_occurrences"),
                ("excluded_peptide_windows", "n_excluded_windows"),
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
        f"elapsed_seconds={ended - started_at_epoch:.6f}\n",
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
        raise RuntimeError(f"Existing running marker blocks S3: {running}")
    (stage_root / ".failed").unlink(missing_ok=True)
    (stage_root / ".done").unlink(missing_ok=True)
    state = {
        "run_id": run_id,
        "running": running,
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
    """Publish completion only after tables, logs and blocking QC pass."""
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
    """Record failure and ensure a failed run cannot retain completion."""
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
                max(0.0, time.monotonic() - float(state["started_monotonic"])), 6
            ),
            "traceback": "".join(
                traceback.format_exception(type(error), error, error.__traceback__)
            ),
        },
    )
    (stage_root / ".done").unlink(missing_ok=True)
    (stage_root / ".running").unlink(missing_ok=True)
