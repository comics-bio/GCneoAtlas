# Biological logic | Neojunctions | S1 Event and transcript interpretation
# Verify completion and consistency of the S0 lineage bundle before recording S1 execution.
# Keep projection counts and output evidence associated with the current run.
# An incomplete projection job cannot establish that a retained junction lacks a
# compatible transcript.

"""08: Local S1 run state, parent admission, evidence and non-hash manifests."""

from __future__ import annotations

import csv
import json
import os
import platform
import signal
import threading
import time
import traceback as traceback_module
from datetime import datetime, timezone
from importlib import import_module
from pathlib import Path


SHA256_NOT_COMPUTED = "not_computed"

_io = import_module("01_io")
write_tsv_atomic = _io.write_tsv_atomic


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def count_tsv_rows(path: Path) -> int:
    """Count TSV data rows without loading the table."""
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        first = handle.readline()
        if not first:
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _line in handle)


def directory_size(path: Path) -> tuple[int, int]:
    """Return recursive file count and bytes without reading file contents."""
    root = Path(path).resolve()
    if not root.is_dir():
        raise NotADirectoryError(root)
    files = [item for item in root.rglob("*") if item.is_file()]
    if not files:
        raise ValueError(f"Declared artifact directory is empty: {root}")
    return len(files), sum(item.stat().st_size for item in files)


def manifest_rows(
    project_root: Path,
    artifacts: dict[str, Path],
    run_id: str,
    source_id: str,
    stage_id: str,
    *,
    row_counts: dict[str, int] | None = None,
) -> list[dict[str, object]]:
    """Build a sorted size/row-count manifest without content hashing."""
    root = Path(project_root).resolve()
    rows: list[dict[str, object]] = []
    for artifact_id, path in sorted(artifacts.items()):
        resolved = Path(path).resolve()
        if not resolved.is_file() and not resolved.is_dir():
            raise FileNotFoundError(f"Missing declared artifact {artifact_id}: {resolved}")
        relative = (
            resolved.relative_to(root).as_posix() if root in resolved.parents else str(resolved)
        )
        if resolved.is_dir():
            file_count, size_bytes = directory_size(resolved)
            row_count: object = f"directory_files={file_count}"
        else:
            size_bytes = resolved.stat().st_size
            if resolved.suffix == ".tsv":
                row_count = (
                    int(row_counts[artifact_id])
                    if row_counts is not None and artifact_id in row_counts
                    else count_tsv_rows(resolved)
                )
            else:
                row_count = ""
        rows.append(
            {
                "run_id": run_id,
                "source_id": source_id,
                "stage_id": stage_id,
                "artifact_id": artifact_id,
                "artifact_path": relative,
                "file_size_bytes": size_bytes,
                "row_count": row_count,
                "sha256": SHA256_NOT_COMPUTED,
            }
        )
    return rows


def require_done(
    stage_root: Path,
    *,
    project_root: Path,
    row_count_artifacts: set[str] | None = None,
    progress=None,
) -> dict[str, object]:
    """Check all artifact sizes; recount only the declared consumed TSVs if given."""
    stage_root = Path(stage_root).resolve()
    if (stage_root / ".running").exists() or (stage_root / ".failed").exists():
        raise RuntimeError(f"Upstream stage is incomplete or failed: {stage_root}")
    done = stage_root / ".done"
    if not done.is_file():
        raise FileNotFoundError(f"Missing upstream completion seal: {done}")
    payload = json.loads(done.read_text(encoding="utf-8"))
    if payload.get("status") != "complete" or payload.get("blocking_qc_status") != "pass":
        raise ValueError(f"Invalid upstream completion seal: {done}")

    manifest = stage_root / "logs" / "05_output_manifest.tsv"
    if not manifest.is_file():
        raise FileNotFoundError(f"Missing upstream output manifest: {manifest}")
    with manifest.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"Empty upstream output manifest: {manifest}")
    root = Path(project_root).resolve()
    if row_count_artifacts is not None:
        missing = row_count_artifacts - {row["artifact_id"] for row in rows}
        if missing:
            raise ValueError(f"Upstream manifest lacks consumed artifacts: {sorted(missing)}")
    for row in rows:
        declared = Path(str(row.get("artifact_path", "")).strip())
        path = declared if declared.is_absolute() else root / declared
        if not path.is_file() and not path.is_dir():
            raise FileNotFoundError(f"Missing upstream artifact: {path}")
        expected_size = str(row.get("file_size_bytes", "")).strip()
        if path.is_file() and expected_size and path.stat().st_size != int(expected_size):
            raise ValueError(f"Upstream artifact size mismatch: {path}")
        expected_rows = str(row.get("row_count", "")).strip()
        recount = row_count_artifacts is None or row["artifact_id"] in row_count_artifacts
        if path.suffix == ".tsv" and expected_rows and recount:
            if progress:
                progress(f"CHECK upstream_rows path={path} expected={expected_rows}")
            if count_tsv_rows(path) != int(expected_rows):
                raise ValueError(f"Upstream artifact row-count mismatch: {path}")
        elif progress:
            progress(
                f"CHECK upstream_size path={path} bytes={path.stat().st_size} "
                "row_scan=not_consumed_by_S1"
            )
    return payload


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
    output_row_counts: dict[str, int] | None = None,
) -> None:
    """Write S1 evidence and manifests without reading artifact contents twice."""
    ended = time.time()
    log_root = Path(stage_root) / "logs"
    metrics = []
    for source_id, counts in sorted(counts_by_source.items()):
        metrics.append(
            {
                "run_id": run_id,
                "source_id": source_id,
                "stage_id": stage_id,
                "started_at_utc": datetime.fromtimestamp(
                    started_at_epoch, timezone.utc
                ).isoformat(),
                "ended_at_utc": datetime.fromtimestamp(ended, timezone.utc).isoformat(),
                "elapsed_seconds": ended - started_at_epoch,
                "hostname": platform.node() or "unknown",
                "python_version": platform.python_version(),
                "pid": os.getpid(),
                **counts,
            }
        )
    write_tsv_atomic(metrics, log_root / "01_run_metrics.tsv")
    write_tsv_atomic(count_flow, log_root / "02_record_count_flow.tsv")
    warning_rows = warnings or [
        {
            "run_id": run_id,
            "source_id": source_id,
            "stage_id": stage_id,
            "step_id": "stage_complete",
            "warning_code": "none",
            "warning_message": "",
        }
        for source_id in sorted(counts_by_source)
    ]
    write_tsv_atomic(warning_rows, log_root / "03_warnings.tsv")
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
        _io.log_progress(
            f"OUTPUT evidence path={path} rows={count_tsv_rows(path)} bytes={path.stat().st_size}",
            log_path=log_root / "stage.log",
        )


def _signal_name(signum: int) -> str:
    """Return a portable, stable signal name for a failure seal."""
    try:
        return signal.Signals(signum).name
    except ValueError:
        return f"SIGNAL_{int(signum)}"


class StageTerminationRequested(BaseException):
    """Control-flow exception raised for an owner termination signal."""

    def __init__(self, signum: int, requested_monotonic: float):
        self.signum = int(signum)
        self.requested_monotonic = float(requested_monotonic)
        super().__init__(f"Stage termination requested by signal {self.signum}")


class StageRunState:
    """Leave explicit .running, .failed and .done evidence for one S1 run."""

    def __init__(self, stage_root: Path, run_id: str, stage_id: str):
        self.stage_root = Path(stage_root)
        self.run_id = run_id
        self.stage_id = stage_id
        self.running = self.stage_root / ".running"
        self.failed = self.stage_root / ".failed"
        self.done = self.stage_root / ".done"
        self.owner_pid: int | None = None
        self._started_monotonic: float | None = None
        self._termination_signal: int | None = None
        self._termination_requested_monotonic: float | None = None
        self._previous_signal_handlers: dict[int, object] = {}
        self._signal_handlers_installed = False
        self._finalizing = False
        self._completed = False

    @staticmethod
    def _write_json(path: Path, payload: dict[str, object]) -> None:
        temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
        try:
            temporary.write_text(
                json.dumps(
                    payload,
                    indent=2,
                    sort_keys=True,
                    ensure_ascii=True,
                )
                + "\n",
                encoding="utf-8",
                newline="\n",
            )
            os.replace(temporary, path)
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise

    def _is_owner_process(self) -> bool:
        return self.owner_pid is not None and os.getpid() == self.owner_pid

    @staticmethod
    def _termination_signals() -> tuple[int, ...]:
        signals = [int(signal.SIGTERM)]
        sighup = getattr(signal, "SIGHUP", None)
        if sighup is not None:
            signals.append(int(sighup))
        return tuple(dict.fromkeys(signals))

    def _install_termination_handlers(self) -> None:
        if threading.current_thread() is not threading.main_thread():
            return
        installed: dict[int, object] = {}
        try:
            for signum in self._termination_signals():
                installed[signum] = signal.getsignal(signum)
                signal.signal(signum, self._handle_termination_signal)
        except BaseException:
            for signum, previous in installed.items():
                signal.signal(signum, previous)
            raise
        self._previous_signal_handlers = installed
        self._signal_handlers_installed = bool(installed)

    def _restore_termination_handlers(self) -> None:
        if not self._signal_handlers_installed or not self._is_owner_process():
            return
        try:
            for signum, previous in self._previous_signal_handlers.items():
                signal.signal(signum, previous)
        finally:
            self._previous_signal_handlers = {}
            self._signal_handlers_installed = False

    def _handle_termination_signal(self, signum: int, _frame: object) -> None:
        if not self._is_owner_process():
            signal.signal(signum, signal.SIG_DFL)
            os.kill(os.getpid(), signum)
            return
        if self._completed or self._finalizing:
            return
        if self._termination_signal is None:
            self._termination_signal = int(signum)
            self._termination_requested_monotonic = time.monotonic()
        raise StageTerminationRequested(
            self._termination_signal,
            self._termination_requested_monotonic,
        )

    def _elapsed_seconds(self) -> float:
        if self._started_monotonic is None:
            return 0.0
        ended_monotonic = (
            self._termination_requested_monotonic
            if self._termination_requested_monotonic is not None
            else time.monotonic()
        )
        return round(max(0.0, ended_monotonic - self._started_monotonic), 6)

    def _failure_payload(
        self,
        exc_type: type[BaseException],
        exc_value: BaseException,
        traceback: object,
    ) -> dict[str, object]:
        signal_name = ""
        termination_origin = "python_exception"
        if isinstance(exc_value, StageTerminationRequested):
            signal_name = _signal_name(exc_value.signum)
            termination_origin = "signal_handler"
        return {
            "run_id": self.run_id,
            "stage_id": self.stage_id,
            "owner_pid": self.owner_pid,
            "status": "failed",
            "failed_at_utc": utc_now(),
            "error_type": exc_type.__name__,
            "error_message": str(exc_value),
            "signal": signal_name,
            "termination_origin": termination_origin,
            "elapsed_seconds": self._elapsed_seconds(),
            "traceback": "".join(
                traceback_module.format_exception(
                    exc_type,
                    exc_value,
                    traceback,
                )
            ),
        }

    def _write_failure(
        self,
        exc_type: type[BaseException],
        exc_value: BaseException,
        traceback: object,
    ) -> None:
        self._write_json(
            self.failed,
            self._failure_payload(exc_type, exc_value, traceback),
        )
        self.done.unlink(missing_ok=True)
        self.running.unlink(missing_ok=True)
        _io.log_progress(
            f"FAILED run_id={self.run_id} {exc_type.__name__}: {exc_value}",
            log_path=self.stage_root / "logs" / "stage.log",
        )
        with (self.stage_root / "logs" / "stage.log").open("a", encoding="utf-8") as handle:
            handle.write("".join(traceback_module.format_exception(exc_type, exc_value, traceback)))

    def __enter__(self) -> "StageRunState":
        self.stage_root.mkdir(parents=True, exist_ok=True)
        if self.running.exists():
            raise RuntimeError(f"Existing running marker blocks stage: {self.running}")
        (self.stage_root / "logs").mkdir(exist_ok=True)
        _io.log_progress(
            f"START run_id={self.run_id} output={self.stage_root} mode=recompute "
            "existing_derived_tables=overwrite log_mode=append",
            log_path=self.stage_root / "logs" / "stage.log",
        )
        self.failed.unlink(missing_ok=True)
        self.done.unlink(missing_ok=True)
        self.owner_pid = os.getpid()
        self._started_monotonic = time.monotonic()
        try:
            self._install_termination_handlers()
            self._write_json(
                self.running,
                {
                    "run_id": self.run_id,
                    "stage_id": self.stage_id,
                    "status": "running",
                    "hostname": platform.node() or "unknown",
                    "pid": self.owner_pid,
                    "started_at_utc": utc_now(),
                },
            )
        except BaseException as error:
            self._finalizing = True
            try:
                self._write_failure(type(error), error, error.__traceback__)
            finally:
                self._finalizing = False
                self._restore_termination_handlers()
            raise
        return self

    def complete(self, payload: dict[str, object]) -> None:
        """Publish completion only after S1 biological QC and exports pass."""
        if not self._is_owner_process():
            raise RuntimeError("Only the StageRunState owner may publish completion")
        if self._termination_signal is not None:
            raise StageTerminationRequested(
                self._termination_signal,
                self._termination_requested_monotonic,
            )
        seal = {
            "run_id": self.run_id,
            "stage_id": self.stage_id,
            "status": "complete",
            "completed_at_utc": utc_now(),
            **payload,
        }
        self._write_json(self.done, seal)
        self.running.unlink(missing_ok=True)
        self._completed = True
        _io.log_progress(
            f"COMPLETE run_id={self.run_id} elapsed_seconds={self._elapsed_seconds():.1f} marker={self.done}",
            log_path=self.stage_root / "logs" / "stage.log",
        )

    def __exit__(self, exc_type, exc_value, traceback) -> bool:
        if not self._is_owner_process():
            return False
        self._finalizing = True
        try:
            if exc_type is None:
                if self.running.exists():
                    try:
                        raise RuntimeError(
                            f"Stage exited without calling complete(): {self.stage_id}"
                        )
                    except RuntimeError as error:
                        self._write_failure(type(error), error, error.__traceback__)
                        raise
                return False
            self._write_failure(exc_type, exc_value, traceback)
            return False
        finally:
            self._finalizing = False
            self._restore_termination_handlers()
