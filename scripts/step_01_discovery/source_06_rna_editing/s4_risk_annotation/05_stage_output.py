# Biological logic | RNA editing | S4 Reference and risk assessment
# Persist risk evidence and membership at their distinct biological grains and record
# the input and output counts.
# Mark completion only after the corresponding screening and QC results are available
# for this run.

"""Write Editing S4 tables, hash-free manifests and run-state markers."""

from __future__ import annotations

import csv
import importlib
import json
import os
import platform
import time
import traceback
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Mapping, Sequence

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S4"
SHA256_NOT_COMPUTED = "not_computed"
# =============================================================================

STAGE_ROOT = Path(__file__).resolve().parent
ANALYSIS = importlib.import_module("source_06_rna_editing.s4_risk_annotation.03_risk_analysis")
QUALITY = importlib.import_module("source_06_rna_editing.s4_risk_annotation.04_quality_control")
if Path(ANALYSIS.__file__).resolve() != (STAGE_ROOT / "03_risk_analysis.py").resolve():
    raise ImportError("Loaded unexpected Editing S4 risk-analysis module")
if Path(QUALITY.__file__).resolve() != (STAGE_ROOT / "04_quality_control.py").resolve():
    raise ImportError("Loaded unexpected Editing S4 quality-control module")

OUTPUT_FILENAMES = {
    "risk": "01_risk_annotation.tsv",
    "membership": "02_candidate_membership.tsv",
    "s4_qc": "03_qc.tsv",
}
OUTPUT_COLUMNS = {
    "risk": ANALYSIS.RISK_COLUMNS,
    "membership": ANALYSIS.MEMBERSHIP_COLUMNS,
    "s4_qc": QUALITY.QC_COLUMNS,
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


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def write_json_atomic(path: Path, payload: Mapping[str, object]) -> None:
    path = Path(path)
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


def write_tsv_atomic(
    path: Path,
    rows: Sequence[Mapping[str, object]],
    columns: tuple[str, ...],
) -> None:
    """Atomically replace one stable UTF-8/LF TSV."""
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


def begin_stage(stage_root: Path, run_id: str) -> None:
    """Invalidate an older completion state before writing new output."""
    stage_root = Path(stage_root)
    stage_root.mkdir(parents=True, exist_ok=True)
    running = stage_root / ".running"
    if running.exists():
        raise RuntimeError(f"Existing running marker blocks Editing S4: {running}")
    (stage_root / ".done").unlink(missing_ok=True)
    (stage_root / ".failed").unlink(missing_ok=True)
    write_json_atomic(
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


def fail_stage(stage_root: Path, run_id: str, error: BaseException) -> None:
    stage_root = Path(stage_root)
    write_json_atomic(
        stage_root / ".failed",
        {
            "run_id": run_id,
            "stage_id": STAGE_ID,
            "status": "failed",
            "failed_at_utc": utc_now(),
            "error_type": type(error).__name__,
            "error_message": str(error),
            "traceback": traceback.format_exc(),
        },
    )
    (stage_root / ".done").unlink(missing_ok=True)
    (stage_root / ".running").unlink(missing_ok=True)


def complete_stage(stage_root: Path, run_id: str) -> None:
    stage_root = Path(stage_root)
    write_json_atomic(
        stage_root / ".done",
        {
            "run_id": run_id,
            "stage_id": STAGE_ID,
            "status": "complete",
            "completed_at_utc": utc_now(),
            "output_manifest_sha256": SHA256_NOT_COMPUTED,
            "blocking_qc_status": "pass",
        },
    )
    (stage_root / ".running").unlink(missing_ok=True)


def output_paths(stage_root: Path) -> dict[str, Path]:
    stage_root = Path(stage_root)
    return {
        artifact_id: stage_root / filename for artifact_id, filename in OUTPUT_FILENAMES.items()
    }


def publish_tables(
    stage_root: Path,
    risk: Sequence[Mapping[str, object]],
    membership: Sequence[Mapping[str, object]],
    qc_rows: Sequence[Mapping[str, object]],
) -> dict[str, Path]:
    rows_by_artifact = {
        "risk": risk,
        "membership": membership,
        "s4_qc": qc_rows,
    }
    paths = output_paths(stage_root)
    for artifact_id in OUTPUT_FILENAMES:
        write_tsv_atomic(
            paths[artifact_id],
            rows_by_artifact[artifact_id],
            OUTPUT_COLUMNS[artifact_id],
        )
    return paths


def count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _ in handle)


def _artifact_path(path: Path, project_root: Path) -> str:
    resolved = Path(path).resolve()
    root = Path(project_root).resolve()
    if resolved == root or root in resolved.parents:
        return resolved.relative_to(root).as_posix()
    return str(resolved)


def manifest_rows(
    project_root: Path,
    artifacts: Mapping[str, Path],
    run_id: str,
) -> list[dict[str, object]]:
    """Describe artifact path, size and TSV row count without content hashes."""
    rows: list[dict[str, object]] = []
    for artifact_id, path in sorted(artifacts.items()):
        path = Path(path)
        if not path.is_file():
            raise FileNotFoundError(f"Missing Editing S4 artifact: {path}")
        rows.append(
            {
                "run_id": run_id,
                "source_id": SOURCE_ID,
                "stage_id": STAGE_ID,
                "artifact_id": artifact_id,
                "artifact_path": _artifact_path(path, project_root),
                "file_size_bytes": path.stat().st_size,
                "row_count": count_tsv_rows(path) if path.suffix == ".tsv" else "",
                "sha256": SHA256_NOT_COMPUTED,
            }
        )
    return rows


def write_stage_evidence(
    *,
    project_root: Path,
    stage_root: Path,
    run_id: str,
    started_at_epoch: float,
    input_paths: Mapping[str, Path],
    output_artifacts: Mapping[str, Path],
    counts: Mapping[str, int],
) -> None:
    """Write the existing evidence files with hash fields not computed."""
    ended = time.time()
    log_root = Path(stage_root) / "logs"
    metrics_columns = (
        "run_id",
        "source_id",
        "stage_id",
        "started_at_utc",
        "ended_at_utc",
        "elapsed_seconds",
        "hostname",
        "python_version",
        "pid",
        "n_input_occurrences",
        "n_unique_candidate_memberships",
        "n_pass",
        "n_fail",
    )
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
            "n_input_occurrences": counts["n_input_occurrences"],
            "n_unique_candidate_memberships": counts["n_unique_candidate_memberships"],
            "n_pass": counts["n_pass"],
            "n_fail": counts["n_fail"],
        }
    ]
    write_tsv_atomic(log_root / "01_run_metrics.tsv", metrics, metrics_columns)

    count_flow = [
        {
            "run_id": run_id,
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "step_order": order,
            "step_id": step_id,
            "record_count": count,
        }
        for order, step_id, count in (
            (1, "peptide_occurrences", counts["n_input_occurrences"]),
            (
                2,
                "unique_event_transcript_peptide_candidates",
                counts["n_unique_candidate_memberships"],
            ),
            (3, "candidate_membership_included", counts["n_pass"]),
            (4, "candidate_membership_excluded", counts["n_fail"]),
        )
    ]
    write_tsv_atomic(
        log_root / "02_record_count_flow.tsv",
        count_flow,
        (
            "run_id",
            "source_id",
            "stage_id",
            "step_order",
            "step_id",
            "record_count",
        ),
    )
    write_tsv_atomic(
        log_root / "03_warnings.tsv",
        [
            {
                "run_id": run_id,
                "source_id": SOURCE_ID,
                "stage_id": STAGE_ID,
                "step_id": "stage_complete",
                "warning_code": "none",
                "warning_message": "",
            }
        ],
        (
            "run_id",
            "source_id",
            "stage_id",
            "step_id",
            "warning_code",
            "warning_message",
        ),
    )
    write_tsv_atomic(
        log_root / "04_input_manifest.tsv",
        manifest_rows(project_root, input_paths, run_id),
        MANIFEST_COLUMNS,
    )
    write_tsv_atomic(
        log_root / "05_output_manifest.tsv",
        manifest_rows(project_root, output_artifacts, run_id),
        MANIFEST_COLUMNS,
    )
    (log_root / "stage.log").write_text(
        f"run_id={run_id}\nstage_id={STAGE_ID}\nstatus=complete\n"
        f"elapsed_seconds={ended - started_at_epoch:.6f}\n",
        encoding="utf-8",
        newline="\n",
    )
