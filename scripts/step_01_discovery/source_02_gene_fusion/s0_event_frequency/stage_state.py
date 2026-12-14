# Biological logic | Gene fusions | S0 Event frequency
# Track whether a fusion stage completed with usable evidence before a downstream stage reads it.
# A running, interrupted or failed computation cannot be interpreted as an observed
# absence of fusion calls.
# Preserve failure information for review.

"""Fail-closed .running/.failed/.done state management."""

from __future__ import annotations

import json
import os
import platform
import signal
import threading
import time
import traceback as traceback_module
from datetime import datetime, timezone
from pathlib import Path

from manifests import sha256_file, verify_manifest_artifacts


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _signal_name(signum: int) -> str:
    """Return a portable, stable signal name for a failure seal."""
    try:
        return signal.Signals(signum).name
    except ValueError:
        return f"SIGNAL_{int(signum)}"


class StageTerminationRequested(BaseException):
    """Uncatchable-by-default control-flow exception for an owner termination."""

    def __init__(self, signum: int, requested_monotonic: float):
        self.signum = int(signum)
        self.requested_monotonic = float(requested_monotonic)
        super().__init__(f"Stage termination requested by signal {self.signum}")


class StageRunState:
    """Context manager that leaves explicit failure evidence on exceptions."""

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
                json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n",
                encoding="utf-8",
                newline="\n",
            )
            os.replace(temporary, path)
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise

    def _is_owner_process(self) -> bool:
        """Return whether this process owns the stage marker lifecycle."""
        return self.owner_pid is not None and os.getpid() == self.owner_pid

    @staticmethod
    def _termination_signals() -> tuple[int, ...]:
        """List the portable termination signals available in this interpreter."""
        signals = [int(signal.SIGTERM)]
        sighup = getattr(signal, "SIGHUP", None)
        if sighup is not None:
            signals.append(int(sighup))
        return tuple(dict.fromkeys(signals))

    def _install_termination_handlers(self) -> None:
        """Install owner-only handlers without changing non-main-thread callers."""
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
        """Restore the process handlers installed for this owner context only."""
        if not self._signal_handlers_installed or not self._is_owner_process():
            return
        try:
            for signum, previous in self._previous_signal_handlers.items():
                signal.signal(signum, previous)
        finally:
            self._previous_signal_handlers = {}
            self._signal_handlers_installed = False

    def _handle_termination_signal(self, signum: int, _frame: object) -> None:
        """Convert owner TERM/HUP into control flow without signal-handler I/O."""
        if not self._is_owner_process():
            # Fork children inherit this bound handler. They must neither update
            # parent state nor survive a process-group termination independently.
            signal.signal(signum, signal.SIG_DFL)
            os.kill(os.getpid(), signum)
            return
        if self._completed or self._finalizing:
            return
        if self._termination_signal is None:
            # Python executes this callback in the owner main thread at a safe
            # point. Keep it memory-only: file state belongs to __exit__.
            self._termination_signal = int(signum)
            self._termination_requested_monotonic = time.monotonic()
        raise StageTerminationRequested(
            self._termination_signal,
            self._termination_requested_monotonic,
        )

    def _elapsed_seconds(self) -> float:
        """Return monotonic elapsed time even when wall-clock time changes."""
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
        """Build a backwards-compatible failure record with termination context."""
        signal_name = ""
        termination_origin = "python_exception"
        if isinstance(exc_value, StageTerminationRequested):
            signal_name = _signal_name(exc_value.signum)
            termination_origin = "signal_handler"
        formatted_traceback = "".join(
            traceback_module.format_exception(exc_type, exc_value, traceback)
        )
        return {
            "run_id": self.run_id,
            "stage_id": self.stage_id,
            "owner_pid": self.owner_pid,
            "status": "failed",
            "failed_at_utc": utc_now(),
            # Existing consumers rely on these two fields.
            "error_type": exc_type.__name__,
            "error_message": str(exc_value),
            # Additive operational provenance.
            "signal": signal_name,
            "termination_origin": termination_origin,
            "elapsed_seconds": self._elapsed_seconds(),
            "traceback": formatted_traceback,
        }

    def _write_failure(
        self,
        exc_type: type[BaseException],
        exc_value: BaseException,
        traceback: object,
    ) -> None:
        """Seal failure before removing active-state breadcrumbs."""
        self._write_json(self.failed, self._failure_payload(exc_type, exc_value, traceback))
        self.done.unlink(missing_ok=True)
        self.running.unlink(missing_ok=True)

    def __enter__(self) -> "StageRunState":
        self.stage_root.mkdir(parents=True, exist_ok=True)
        if self.running.exists():
            raise RuntimeError(f"Existing running marker blocks stage: {self.running}")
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
        """Publish the completion seal only after all validation passes."""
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


def _find_project_root(stage_root: Path) -> Path:
    """Locate the 02_project root used to resolve relative manifest paths."""
    resolved = Path(stage_root).resolve()
    for candidate in (resolved, *resolved.parents):
        if (candidate / "scripts/step_01_discovery/shared/table_keys.py").is_file():
            return candidate
    raise FileNotFoundError(f"Cannot locate project root for stage output manifest: {stage_root}")


def require_done(stage_root: Path, *, project_root: Path | None = None) -> dict[str, object]:
    """Admit an upstream stage only when its seal and output manifest agree."""
    stage_root = Path(stage_root)
    done = stage_root / ".done"
    if (stage_root / ".running").exists() or (stage_root / ".failed").exists():
        raise RuntimeError(f"Upstream stage is incomplete or failed: {stage_root}")
    if not done.is_file():
        raise FileNotFoundError(f"Missing upstream completion seal: {done}")
    payload = json.loads(done.read_text(encoding="utf-8"))
    if payload.get("status") != "complete" or payload.get("blocking_qc_status") != "pass":
        raise ValueError(f"Invalid upstream completion seal: {done}")
    manifest = stage_root / "logs" / "05_output_manifest.tsv"
    if not manifest.is_file() or sha256_file(manifest) != payload.get("output_manifest_sha256"):
        raise ValueError(f"Upstream output manifest is missing or stale: {stage_root}")
    verify_manifest_artifacts(
        Path(project_root).resolve()
        if project_root is not None
        else _find_project_root(stage_root),
        manifest,
    )
    return payload
