# Biological logic | Annotated splice junctions | S2 Sequence reconstruction
# Verify that the native S1 carrier models and segment maps belong to the completed input run.
# Track accepted coding contexts separately from failures, including missing
# translation evidence.
# An interrupted model lookup cannot justify a biological exclusion.

"""06: Local S2 admission, run state, evidence, and non-hash manifests."""

from __future__ import annotations

import csv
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
# S2 consumes the S0 GTF index, not STAR/GTEx count matrices. Recount only this input.
S0_ROW_COUNT_ARTIFACTS = {"gene_transcript_index", "s0_gene_transcript_index"}
# ============================================================


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def count_tsv_rows(path: Path) -> int:
    """Count data rows without materializing a TSV."""
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        header = handle.readline()
        if not header:
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _line in handle)


def directory_size(path: Path) -> tuple[int, int]:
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
    """Build a deterministic size/row-count manifest without content hashes."""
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
            row_count = (
                int(row_counts[artifact_id])
                if resolved.suffix == ".tsv"
                and row_counts is not None
                and artifact_id in row_counts
                else count_tsv_rows(resolved)
                if resolved.suffix == ".tsv"
                else ""
            )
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


def _read_manifest(path: Path) -> list[dict[str, str]]:
    if not Path(path).is_file():
        raise FileNotFoundError(f"Missing artifact manifest: {path}")
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    if tuple(reader.fieldnames or ()) != MANIFEST_COLUMNS:
        raise ValueError(f"Unexpected artifact manifest schema: {path}")
    if not rows:
        raise ValueError(f"Empty artifact manifest: {path}")
    return rows


def resolve_manifest_artifact_path(
    project_root: Path,
    artifact_path: object,
) -> Path:
    """Resolve a declared path and keep relative paths inside this project."""
    text = str(artifact_path).strip()
    if not text:
        raise ValueError("artifact manifest contains a blank path")
    declared = Path(text)
    resolved = declared.resolve() if declared.is_absolute() else (project_root / declared).resolve()
    root = Path(project_root).resolve()
    if not declared.is_absolute() and resolved != root and root not in resolved.parents:
        raise ValueError(f"artifact manifest path escapes project root: {declared}")
    return resolved


def validate_manifest_artifact(
    *,
    project_root: Path,
    manifest_path: Path,
    artifact_id: str,
    expected_path: Path,
    source_id: str,
    stage_id: str,
    require_hash_disabled: bool,
    measured_rows: dict[Path, int],
) -> dict[str, str]:
    """Validate one exact artifact identity, path, size, and TSV row count."""
    rows = [row for row in _read_manifest(manifest_path) if row["artifact_id"] == artifact_id]
    if len(rows) != 1:
        raise ValueError(f"Manifest must contain exactly one {artifact_id!r} artifact")
    row = rows[0]
    if row["source_id"] != source_id or row["stage_id"] != stage_id:
        raise ValueError(f"Manifest identity mismatch for {artifact_id}")
    expected = Path(expected_path).resolve()
    observed = resolve_manifest_artifact_path(project_root, row["artifact_path"])
    if observed != expected:
        raise ValueError(f"Manifest path differs for {artifact_id}")
    if not expected.is_file():
        raise FileNotFoundError(f"Missing declared artifact {artifact_id}: {expected}")
    if int(row["file_size_bytes"]) != expected.stat().st_size:
        raise ValueError(f"Manifest file size differs for {artifact_id}")
    if expected.suffix == ".tsv":
        if expected not in measured_rows:
            measured_rows[expected] = count_tsv_rows(expected)
        if int(row["row_count"]) != measured_rows[expected]:
            raise ValueError(f"Manifest row count differs for {artifact_id}")
    if require_hash_disabled and row["sha256"] != SHA256_NOT_COMPUTED:
        raise ValueError(f"Artifact hashing must be disabled for {artifact_id}")
    return row


def require_done(
    stage_root: Path, *, project_root: Path, measured_rows: dict[Path, int]
) -> dict[str, object]:
    """Check all upstream paths/sizes; recount S1 tables and the consumed S0 index."""
    stage_root = Path(stage_root).resolve()
    if (stage_root / ".running").exists() or (stage_root / ".failed").exists():
        raise RuntimeError(f"Upstream stage is incomplete or failed: {stage_root}")
    done_path = stage_root / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing upstream completion seal: {done_path}")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if payload.get("status") != "complete" or payload.get("blocking_qc_status") != "pass":
        raise ValueError(f"Invalid upstream completion seal: {done_path}")
    manifest_path = stage_root / "logs" / "05_output_manifest.tsv"
    for row in _read_manifest(manifest_path):
        artifact = resolve_manifest_artifact_path(project_root, row["artifact_path"])
        if not artifact.is_file() and not artifact.is_dir():
            raise FileNotFoundError(f"Missing upstream artifact: {artifact}")
        if artifact.is_file() and row["file_size_bytes"]:
            if artifact.stat().st_size != int(row["file_size_bytes"]):
                raise ValueError(f"Upstream artifact size mismatch: {artifact}")
        recount = payload.get("stage_id") != "S0" or row["artifact_id"] in S0_ROW_COUNT_ARTIFACTS
        if recount and artifact.suffix == ".tsv" and row["row_count"]:
            measured_rows[artifact] = count_tsv_rows(artifact)
            if measured_rows[artifact] != int(row["row_count"]):
                raise ValueError(f"Upstream artifact row-count mismatch: {artifact}")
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
    input_row_counts: dict[str, int],
    output_row_counts: dict[str, int] | None = None,
) -> None:
    """Write run metrics and manifests without calculating content hashes."""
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
                project_root, input_paths, run_id, source_id, stage_id, row_counts=input_row_counts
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
    with (log_root / "stage.log").open("a", encoding="utf-8", newline="\n") as handle:
        handle.write(
            f"run_id={run_id}\nstage_id={stage_id}\nstatus=evidence_written\n"
            f"elapsed_seconds={ended - started_at_epoch:.6f}\n"
        )


class StageRunState:
    """Leave explicit .running, .failed, and .done state for one S2 run."""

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
