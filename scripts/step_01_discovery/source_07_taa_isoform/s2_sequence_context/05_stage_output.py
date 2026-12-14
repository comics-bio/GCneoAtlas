# Biological logic | Tumor-associated isoforms | S2 Sequence reconstruction
# Save validated native sequences and their reconstruction failures separately.
# Confirm the output accounts for the selected S1 contexts before recording completion.
# A failed comparator model must not silently erase the valid source or become a peptide source.

"""Hash-free run state, evidence tables, and completion seal for TAA S2."""

from __future__ import annotations

import csv
import json
import os
import platform
import signal
import sys
import threading
import time
import traceback as traceback_module
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterator, Mapping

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


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


class StageTerminationRequested(BaseException):
    def __init__(self, signum: int):
        self.signum = int(signum)
        super().__init__(f"Stage termination requested by signal {self.signum}")


class StageRunState:
    """Own one S2 marker lifecycle and publish completion only explicitly."""

    def __init__(self, stage_root: Path, run_id: str, stage_id: str):
        self.stage_root = Path(stage_root)
        self.run_id = str(run_id)
        self.stage_id = str(stage_id)
        self.running = self.stage_root / ".running"
        self.failed = self.stage_root / ".failed"
        self.done = self.stage_root / ".done"
        self.owner_pid: int | None = None
        self.started_monotonic: float | None = None
        self.previous_handlers: dict[int, object] = {}
        self.completed = False

    @staticmethod
    def _write_json(path: Path, payload: dict[str, object]) -> None:
        temporary = path.with_name(f".{path.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp")
        try:
            temporary.write_text(
                json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n",
                encoding="utf-8",
                newline="\n",
            )
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)

    def _is_owner(self) -> bool:
        return self.owner_pid is not None and self.owner_pid == os.getpid()

    def _signals(self) -> tuple[int, ...]:
        values = [int(signal.SIGTERM)]
        sighup = getattr(signal, "SIGHUP", None)
        if sighup is not None:
            values.append(int(sighup))
        return tuple(dict.fromkeys(values))

    def _handle_signal(self, signum: int, _frame: object) -> None:
        if not self._is_owner():
            signal.signal(signum, signal.SIG_DFL)
            os.kill(os.getpid(), signum)
            return
        raise StageTerminationRequested(signum)

    def _install_handlers(self) -> None:
        if threading.current_thread() is not threading.main_thread():
            return
        for signum in self._signals():
            self.previous_handlers[signum] = signal.getsignal(signum)
            signal.signal(signum, self._handle_signal)

    def _restore_handlers(self) -> None:
        if not self._is_owner():
            return
        for signum, handler in self.previous_handlers.items():
            signal.signal(signum, handler)
        self.previous_handlers = {}

    def __enter__(self) -> "StageRunState":
        self.stage_root.mkdir(parents=True, exist_ok=True)
        if self.running.exists():
            raise RuntimeError(f"Existing running marker blocks stage: {self.running}")
        self.failed.unlink(missing_ok=True)
        self.done.unlink(missing_ok=True)
        self.owner_pid = os.getpid()
        self.started_monotonic = time.monotonic()
        self._install_handlers()
        self._write_json(
            self.running,
            {
                "run_id": self.run_id,
                "stage_id": self.stage_id,
                "status": "running",
                "hostname": platform.node() or "unknown",
                "pid": self.owner_pid,
                "started_at_utc": _utc_now(),
            },
        )
        return self

    def complete(self, payload: dict[str, object]) -> None:
        if not self._is_owner():
            raise RuntimeError("Only the TAA S2 owner may publish completion")
        self._write_json(
            self.done,
            {
                "run_id": self.run_id,
                "stage_id": self.stage_id,
                "status": "complete",
                "completed_at_utc": _utc_now(),
                **payload,
            },
        )
        self.running.unlink(missing_ok=True)
        self.completed = True

    def __exit__(self, exc_type, exc_value, traceback) -> bool:
        try:
            if exc_type is None:
                if not self.completed:
                    error = RuntimeError(
                        f"Stage exited without calling complete(): {self.stage_id}"
                    )
                    self._write_failure(type(error), error, error.__traceback__)
                    raise error
                return False
            self._write_failure(exc_type, exc_value, traceback)
            return False
        finally:
            self._restore_handlers()

    def _write_failure(
        self,
        exc_type: type[BaseException],
        exc_value: BaseException,
        traceback: object,
    ) -> None:
        elapsed = (
            max(0.0, time.monotonic() - self.started_monotonic)
            if self.started_monotonic is not None
            else 0.0
        )
        signal_name = ""
        if isinstance(exc_value, StageTerminationRequested):
            try:
                signal_name = signal.Signals(exc_value.signum).name
            except ValueError:
                signal_name = f"SIGNAL_{exc_value.signum}"
        self._write_json(
            self.failed,
            {
                "run_id": self.run_id,
                "stage_id": self.stage_id,
                "owner_pid": self.owner_pid,
                "status": "failed",
                "failed_at_utc": _utc_now(),
                "error_type": exc_type.__name__,
                "error_message": str(exc_value),
                "signal": signal_name,
                "elapsed_seconds": round(elapsed, 6),
                "traceback": "".join(
                    traceback_module.format_exception(exc_type, exc_value, traceback)
                ),
            },
        )
        self.done.unlink(missing_ok=True)
        self.running.unlink(missing_ok=True)


@contextmanager
def stage_run(stage_root: Path, stage_id: str) -> Iterator[dict[str, object]]:
    run_id = (
        f"{stage_id}-{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}-{uuid.uuid4().hex[:8]}"
    )
    manager = StageRunState(stage_root, run_id, stage_id)
    with manager:
        yield {
            "manager": manager,
            "run_id": run_id,
            "stage_id": stage_id,
            "started_at_epoch": time.time(),
            "started_at_utc": _utc_now(),
        }


def _count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _line in handle)


def _directory_metrics(path: Path) -> tuple[int, int]:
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
    project = Path(project_root).resolve()
    rows: list[dict[str, object]] = []
    for artifact_id, artifact_path in sorted(artifacts.items()):
        path = Path(artifact_path).resolve()
        if not path.is_file() and not path.is_dir():
            raise FileNotFoundError(f"Missing declared artifact {artifact_id}: {path}")
        relative = (
            path.relative_to(project).as_posix()
            if path == project or project in path.parents
            else str(path)
        )
        if path.is_dir():
            file_count, size_bytes = _directory_metrics(path)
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


def _write_tsv(path: Path, rows: list[dict[str, object]], columns: tuple[str, ...]) -> None:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.{uuid.uuid4().hex}.tmp")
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
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)


def _code_universe(stage_code_root: Path) -> dict[str, Path]:
    root = Path(stage_code_root)
    files = [root / "run_sequence_context.py"]
    files.extend(sorted(root.glob("[0-9][0-9]_*.py")))
    if any(not path.is_file() for path in files):
        raise FileNotFoundError("TAA S2 local code universe is incomplete")
    return {f"s2_code_{index:02d}_{path.name}": path for index, path in enumerate(files, start=1)}


def complete_stage_without_hashes(
    *,
    project_root: Path,
    stage_code_root: Path,
    stage_root: Path,
    state: Mapping[str, object],
    outputs: Mapping[str, Path],
    inputs: Mapping[str, Path],
    parameters: Mapping[str, object],
    counts: Mapping[str, int],
    output_row_counts: Mapping[str, int],
) -> None:
    required_counts = {
        "n_input",
        "n_pass",
        "n_fail",
        "n_unique_events",
        "n_unique_contexts",
        "n_unique_peptides",
    }
    if set(counts) != required_counts:
        raise ValueError("Formal TAA S2 count contract mismatch")
    if int(counts["n_input"]) != int(counts["n_pass"]) + int(counts["n_fail"]):
        raise ValueError("Formal TAA S2 relation partition is not closed")

    run_id = str(state["run_id"])
    stage_id = str(state["stage_id"])
    logs = Path(stage_root) / "logs"
    _write_tsv(
        logs / "03_input_manifest.tsv",
        _manifest_rows(project_root, inputs, run_id, stage_id),
        MANIFEST_COLUMNS,
    )
    _write_tsv(
        logs / "04_code_manifest.tsv",
        _manifest_rows(project_root, _code_universe(stage_code_root), run_id, stage_id),
        MANIFEST_COLUMNS,
    )
    _write_tsv(
        logs / "05_output_manifest.tsv",
        _manifest_rows(
            project_root,
            outputs,
            run_id,
            stage_id,
            row_counts=output_row_counts,
        ),
        MANIFEST_COLUMNS,
    )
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
    _write_tsv(
        logs / "02_parameters.tsv",
        parameter_rows,
        ("run_id", "source_id", "stage_id", "parameter", "value_json"),
    )
    metrics = [
        {
            "run_id": run_id,
            "source_id": "TAA",
            "stage_id": stage_id,
            "started_at_utc": state["started_at_utc"],
            "ended_at_utc": _utc_now(),
            "elapsed_seconds": time.time() - float(state["started_at_epoch"]),
            "warning_count": 0,
            **counts,
        }
    ]
    _write_tsv(logs / "01_run_metrics.tsv", metrics, tuple(metrics[0]))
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
    _write_tsv(logs / "06_runtime_identity.tsv", runtime, tuple(runtime[0]))

    manager = state.get("manager")
    if manager is None or not hasattr(manager, "complete"):
        raise ValueError("TAA S2 state lacks its StageRunState manager")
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
