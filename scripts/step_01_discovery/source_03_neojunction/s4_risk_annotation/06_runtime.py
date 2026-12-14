# Biological logic | Neojunctions | S4 Reference and risk assessment
# Record whether the S4 reference checks and membership outputs completed together.
# Track the evaluated inputs and emitted tables for the same run.
# An interrupted protein scan cannot establish that a peptide is absent from the
# reference proteome.

"""06: S4 run state, evidence tables, and non-hash artifact manifests."""

from __future__ import annotations

import json
import os
import platform
import time
import traceback as traceback_module
from datetime import datetime, timezone
from importlib import import_module
from pathlib import Path

_io = import_module("01_io")
write_tsv_atomic = _io.write_tsv_atomic


# ======================== PARAMETERS ========================
SHA256_NOT_COMPUTED = "not_computed"
# ============================================================


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def log_message(stage_root: Path, message: str) -> None:
    """Append one timestamped analysis message and immediately flush stdout."""
    line = f"[{utc_now()}] {message}"
    log_path = Path(stage_root) / "logs" / "stage.log"
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("a", encoding="utf-8", newline="\n") as handle:
        handle.write(line + "\n")
    print(line, flush=True)


def count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _line in handle)


def manifest_rows(
    project_root: Path,
    artifacts: dict[str, Path],
    run_id: str,
    source_id: str,
    stage_id: str,
    *,
    row_counts: dict[str, int] | None = None,
) -> list[dict[str, object]]:
    """Describe artifacts by identity, path, size, and rows without hashes."""
    root = Path(project_root).resolve()
    rows: list[dict[str, object]] = []
    for artifact_id, path in sorted(artifacts.items()):
        resolved = Path(path).resolve()
        if not resolved.is_file():
            raise FileNotFoundError(f"Missing declared artifact {artifact_id}: {resolved}")
        relative = (
            resolved.relative_to(root).as_posix() if root in resolved.parents else str(resolved)
        )
        row_count: object = ""
        if resolved.suffix == ".tsv":
            row_count = (
                int(row_counts[artifact_id])
                if row_counts is not None and artifact_id in row_counts
                else count_tsv_rows(resolved)
            )
        rows.append(
            {
                "run_id": run_id,
                "source_id": source_id,
                "stage_id": stage_id,
                "artifact_id": artifact_id,
                "artifact_path": relative,
                "file_size_bytes": resolved.stat().st_size,
                "row_count": row_count,
                "sha256": SHA256_NOT_COMPUTED,
            }
        )
    return rows


def write_stage_evidence(
    *,
    project_root: Path,
    stage_root: Path,
    run_id: str,
    stage_id: str,
    started_at_epoch: float,
    input_paths: dict[str, Path],
    output_paths: dict[str, Path],
    counts_by_source: dict[str, dict[str, object]],
    count_flow: list[dict[str, object]],
    warnings: list[dict[str, object]],
    input_row_counts: dict[str, int] | None = None,
    output_row_counts: dict[str, int] | None = None,
) -> None:
    """Write formal run evidence without reading artifacts to calculate hashes."""
    ended = time.time()
    log_root = Path(stage_root) / "logs"
    metrics = [
        {
            "run_id": run_id,
            "source_id": source_id,
            "stage_id": stage_id,
            "started_at_utc": datetime.fromtimestamp(started_at_epoch, timezone.utc).isoformat(),
            "ended_at_utc": datetime.fromtimestamp(ended, timezone.utc).isoformat(),
            "elapsed_seconds": ended - started_at_epoch,
            "hostname": platform.node() or "unknown",
            "python_version": platform.python_version(),
            "pid": os.getpid(),
            **counts,
        }
        for source_id, counts in sorted(counts_by_source.items())
    ]
    write_tsv_atomic(metrics, log_root / "01_run_metrics.tsv")
    write_tsv_atomic(count_flow, log_root / "02_record_count_flow.tsv")
    write_tsv_atomic(warnings, log_root / "03_warnings.tsv")
    input_rows: list[dict[str, object]] = []
    output_rows: list[dict[str, object]] = []
    for source_id in sorted(counts_by_source):
        input_rows.extend(
            manifest_rows(
                project_root,
                input_paths,
                run_id,
                source_id,
                stage_id,
                row_counts=input_row_counts,
            )
        )
        output_rows.extend(
            manifest_rows(
                project_root,
                output_paths,
                run_id,
                source_id,
                stage_id,
                row_counts=output_row_counts,
            )
        )
    write_tsv_atomic(input_rows, log_root / "04_input_manifest.tsv")
    write_tsv_atomic(output_rows, log_root / "05_output_manifest.tsv")
    for path in sorted(log_root.glob("0[1-5]_*.tsv")):
        log_message(stage_root, f"OUTPUT {path} bytes={path.stat().st_size}")


class StageRunState:
    """Leave explicit .running, .failed, and .done state for one S4 run."""

    def __init__(self, stage_root: Path, run_id: str, stage_id: str):
        self.stage_root = Path(stage_root)
        self.run_id = run_id
        self.stage_id = stage_id
        self.running = self.stage_root / ".running"
        self.failed = self.stage_root / ".failed"
        self.done = self.stage_root / ".done"
        self.started_monotonic = 0.0
        self.completed = False

    @staticmethod
    def _write_json(path: Path, payload: dict[str, object]) -> None:
        temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
        try:
            temporary.write_text(
                json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n",
                encoding="utf-8",
                newline="\n",
            )
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)

    def __enter__(self) -> "StageRunState":
        self.stage_root.mkdir(parents=True, exist_ok=True)
        if self.running.exists():
            raise RuntimeError(f"Existing running marker blocks stage: {self.running}")
        self.failed.unlink(missing_ok=True)
        self.done.unlink(missing_ok=True)
        self.started_monotonic = time.monotonic()
        self._write_json(
            self.running,
            {
                "run_id": self.run_id,
                "stage_id": self.stage_id,
                "status": "running",
                "hostname": platform.node() or "unknown",
                "pid": os.getpid(),
                "started_at_utc": utc_now(),
            },
        )
        log_message(
            self.stage_root, f"START run_id={self.run_id} stage={self.stage_id} mode=recompute"
        )
        return self

    def complete(self, payload: dict[str, object]) -> None:
        self._write_json(
            self.done,
            {
                "run_id": self.run_id,
                "stage_id": self.stage_id,
                "status": "complete",
                "completed_at_utc": utc_now(),
                **payload,
            },
        )
        self.running.unlink(missing_ok=True)
        self.failed.unlink(missing_ok=True)
        self.completed = True
        log_message(
            self.stage_root,
            f"COMPLETE run_id={self.run_id} elapsed_seconds={time.monotonic() - self.started_monotonic:.3f}",
        )

    def __exit__(self, exc_type: object, exc_value: object, traceback: object) -> bool:
        if exc_type is None:
            if not self.completed:
                error = RuntimeError("Stage exited without publishing completion")
                self._write_failure(type(error), error, error.__traceback__)
                raise error
            return False
        self._write_failure(exc_type, exc_value, traceback)
        return False

    def _write_failure(
        self,
        exc_type: type[BaseException],
        exc_value: BaseException,
        traceback: object,
    ) -> None:
        log_message(
            self.stage_root,
            "FAILED "
            + "".join(traceback_module.format_exception(exc_type, exc_value, traceback)).rstrip(),
        )
        self._write_json(
            self.failed,
            {
                "run_id": self.run_id,
                "stage_id": self.stage_id,
                "status": "failed",
                "failed_at_utc": utc_now(),
                "error_type": exc_type.__name__,
                "error_message": str(exc_value),
                "elapsed_seconds": round(max(0.0, time.monotonic() - self.started_monotonic), 6),
                "traceback": "".join(
                    traceback_module.format_exception(exc_type, exc_value, traceback)
                ),
            },
        )
        self.done.unlink(missing_ok=True)
        self.running.unlink(missing_ok=True)
