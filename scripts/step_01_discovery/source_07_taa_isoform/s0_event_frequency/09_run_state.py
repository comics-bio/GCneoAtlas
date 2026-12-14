# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Track S0 start, interruption and completion around the paired expression analysis.
# Only a completed set of transcript frequency and membership tables may supply S1.
# Partial matrix assembly cannot be interpreted as a negative expression result.

"""Self-contained fail-closed TAA S0 running, failure, and completion markers."""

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


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


class StageTerminationRequested(BaseException):
    """Convert TERM/HUP into normal stage-failure finalization."""

    def __init__(self, signum: int):
        self.signum = int(signum)
        super().__init__(f"Stage termination requested by signal {self.signum}")


class StageRunState:
    """Own one stage-marker lifecycle and publish completion only explicitly."""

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
            raise RuntimeError("Only the TAA S0 owner may publish completion")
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
