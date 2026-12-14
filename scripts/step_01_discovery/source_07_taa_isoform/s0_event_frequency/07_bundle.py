# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Publish the transcript expression matrix, recurrence, membership, exclusions and QC together.
# Reconcile the transcript-level counts before replacing the output bundle.
# A row lacking admission must remain attributable to an exclusion or a failed input check.

"""Hash-free evidence writing and whole-bundle atomic publication for TAA S0."""

from __future__ import annotations

import csv
import json
import os
import platform
import shutil
import sys
import time
from datetime import datetime, timezone
from importlib import import_module
from pathlib import Path
from typing import Mapping

write_tsv_atomic = import_module("01_stage_io").write_tsv_atomic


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


def _count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _line in handle)


def _directory_size(path: Path) -> tuple[int, int]:
    files = [item for item in Path(path).rglob("*") if item.is_file()]
    if not files:
        raise ValueError(f"Declared artifact directory is empty: {path}")
    return len(files), sum(item.stat().st_size for item in files)


def _manifest_rows(
    project_root: Path,
    artifacts: Mapping[str, Path],
    run_id: str,
    stage_id: str,
    *,
    row_counts: Mapping[str, int] | None = None,
) -> list[dict[str, object]]:
    """Describe exact artifacts by path, type, size, and rows without reading contents."""
    project = Path(project_root).resolve()
    rows: list[dict[str, object]] = []
    for artifact_id, artifact_path in sorted(artifacts.items()):
        path = Path(artifact_path).resolve()
        if not path.is_file() and not path.is_dir():
            raise FileNotFoundError(f"Missing declared artifact {artifact_id}: {path}")
        relative = path.relative_to(project).as_posix() if project in path.parents else str(path)
        if path.is_dir():
            file_count, size_bytes = _directory_size(path)
            row_count: object = f"directory_files={file_count}"
        else:
            size_bytes = path.stat().st_size
            row_count = (
                int(row_counts[artifact_id])
                if row_counts is not None and artifact_id in row_counts
                else _count_tsv_rows(path)
                if path.suffix == ".tsv"
                else ""
            )
        rows.append(
            {
                "run_id": run_id,
                "source_id": "TAA",
                "stage_id": stage_id,
                "artifact_id": artifact_id,
                "artifact_path": relative,
                "file_size_bytes": size_bytes,
                "row_count": row_count,
                "sha256": "not_computed",
            }
        )
    return rows


def staging_root(final_root: Path, run_id: str) -> Path:
    """Return a unique sibling directory for one complete S0 generation."""
    final = Path(final_root).resolve()
    return final.parent / f".{final.name}.{run_id}.staging"


def _validate_counts(counts: Mapping[str, int]) -> None:
    required = {
        "n_input",
        "n_pass",
        "n_fail",
        "n_unique_events",
        "n_unique_contexts",
        "n_unique_peptides",
    }
    if set(counts) != required:
        raise ValueError(
            f"Formal stage count contract mismatch: observed={sorted(counts)};"
            f"expected={sorted(required)}"
        )
    if int(counts["n_input"]) != int(counts["n_pass"]) + int(counts["n_fail"]):
        raise ValueError("Formal TAA S0 input partition is not closed")


def _code_universe(event_frequency_root: Path) -> dict[str, Path]:
    """List only the stage-local executable surface; no source core is included."""
    root = Path(event_frequency_root)
    files = [root / "run_event_frequency.py"]
    files.extend(sorted(root.glob("[0-9][0-9]_*.py")))
    files.extend(sorted(root.glob("[0-9][0-9]_*.R")))
    if any(not path.is_file() for path in files):
        raise FileNotFoundError("TAA S0 local code universe is incomplete")
    return {f"s0_code_{index:02d}_{path.name}": path for index, path in enumerate(files, start=1)}


def complete_stage_without_hashes(
    *,
    project_root: Path,
    event_frequency_root: Path,
    stage_root: Path,
    state: Mapping[str, object],
    outputs: Mapping[str, Path],
    inputs: Mapping[str, Path],
    parameters: Mapping[str, object],
    counts: Mapping[str, int],
    output_row_counts: Mapping[str, int],
) -> None:
    """Write compatible provenance with every SHA256 field set to not_computed."""
    _validate_counts(counts)
    run_id = str(state["run_id"])
    stage_id = str(state["stage_id"])
    logs = Path(stage_root) / "logs"
    input_rows = _manifest_rows(
        Path(project_root).resolve(),
        dict(inputs),
        run_id,
        stage_id,
    )
    code_rows = _manifest_rows(
        Path(project_root).resolve(),
        _code_universe(event_frequency_root),
        run_id,
        stage_id,
    )
    output_rows = _manifest_rows(
        Path(project_root).resolve(),
        dict(outputs),
        run_id,
        stage_id,
        row_counts=dict(output_row_counts),
    )
    write_tsv_atomic(logs / "03_input_manifest.tsv", input_rows, MANIFEST_COLUMNS)
    write_tsv_atomic(logs / "04_code_manifest.tsv", code_rows, MANIFEST_COLUMNS)
    write_tsv_atomic(logs / "05_output_manifest.tsv", output_rows, MANIFEST_COLUMNS)

    parameter_rows = [
        {
            "run_id": run_id,
            "source_id": "TAA",
            "stage_id": stage_id,
            "parameter": key,
            "value_json": json.dumps(value, sort_keys=True, ensure_ascii=True),
        }
        for key, value in sorted(parameters.items())
    ]
    write_tsv_atomic(
        logs / "02_parameters.tsv",
        parameter_rows,
        ("run_id", "source_id", "stage_id", "parameter", "value_json"),
    )
    ended_at = datetime.now(timezone.utc).isoformat()
    metrics = [
        {
            "run_id": run_id,
            "source_id": "TAA",
            "stage_id": stage_id,
            "started_at_utc": state["started_at_utc"],
            "ended_at_utc": ended_at,
            "elapsed_seconds": time.time() - float(state["started_at_epoch"]),
            "warning_count": 0,
            **counts,
        }
    ]
    write_tsv_atomic(logs / "01_run_metrics.tsv", metrics, tuple(metrics[0]))
    runtime = [
        {
            "run_id": run_id,
            "source_id": "TAA",
            "stage_id": stage_id,
            "hostname": platform.node() or "unknown",
            "pid": os.getpid(),
            "python_version": platform.python_version(),
            "python_executable": sys.executable,
            "platform": platform.platform(),
            "cpu_count": os.cpu_count() or 0,
            "git_commit": "not_computed",
            "git_commit_source": "not_computed",
            "deployment_bundle_sha256": "not_computed",
            "code_manifest_sha256": "not_computed",
        }
    ]
    write_tsv_atomic(logs / "06_runtime_identity.tsv", runtime, tuple(runtime[0]))
    manager = state.get("manager")
    if manager is None or not hasattr(manager, "complete"):
        raise ValueError("TAA S0 state lacks its StageRunState manager")
    manager.complete(
        {
            "blocking_qc_status": "pass",
            "input_manifest_sha256": "not_computed",
            "code_manifest_sha256": "not_computed",
            "output_manifest_sha256": "not_computed",
            "parameters_sha256": "not_computed",
            "runtime_identity_sha256": "not_computed",
            "counts": dict(counts),
            "git_commit": "not_computed",
            "git_commit_source": "not_computed",
            "deployment_bundle_sha256": "not_computed",
        }
    )


def rewrite_output_manifest_paths(project_root: Path, staged_root: Path, final_root: Path) -> None:
    """Rewrite staged artifact paths to the stable final output directory."""
    manifest = Path(staged_root) / "logs" / "05_output_manifest.tsv"
    with manifest.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != MANIFEST_COLUMNS:
            raise ValueError("TAA S0 output manifest schema mismatch")
        rows = list(reader)
    project = Path(project_root).resolve()
    staged = Path(staged_root).resolve()
    final = Path(final_root).resolve()
    staged_prefix = (
        staged.relative_to(project).as_posix()
        if staged == project or project in staged.parents
        else str(staged)
    ).rstrip("/\\") + ("/" if project in staged.parents else os.sep)
    final_prefix = (
        final.relative_to(project).as_posix()
        if final == project or project in final.parents
        else str(final)
    ).rstrip("/\\") + ("/" if project in final.parents else os.sep)
    for row in rows:
        artifact_path = row["artifact_path"]
        if not artifact_path.startswith(staged_prefix):
            raise ValueError("TAA S0 staged output manifest contains an external artifact")
        row["artifact_path"] = final_prefix + artifact_path[len(staged_prefix) :]
    write_tsv_atomic(manifest, rows, MANIFEST_COLUMNS)


def promote_staged_bundle(staged_root: Path, final_root: Path, run_id: str) -> None:
    """Publish one complete S0 generation and remove the transient rollback tree."""
    staged = Path(staged_root).resolve()
    final = Path(final_root).resolve()
    if staged.parent != final.parent or staged == final:
        raise ValueError("TAA S0 staging and final bundles must be distinct siblings")
    if not staged.is_dir() or not (staged / ".done").is_file():
        raise ValueError("TAA S0 staging bundle lacks its completion seal")
    rollback = final.parent / f".{final.name}.{run_id}.rollback"
    if rollback.exists():
        raise FileExistsError(f"TAA S0 rollback path already exists: {rollback}")
    had_previous = final.exists()
    if had_previous:
        final.rename(rollback)
    try:
        staged.rename(final)
    except Exception:
        if had_previous and rollback.exists() and not final.exists():
            rollback.rename(final)
        raise
    if had_previous:
        shutil.rmtree(rollback)
