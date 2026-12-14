# Biological logic | Retained introns | S1 Event and transcript interpretation
# Record the RI transcript-admission tables, positive-patient expression measurements and coding
# projections as one S1 result.
# Keep the association to the upstream event and its patient roster when checking which artifacts
# are ready for reconstruction.

"""Stage-local hash-free runtime for the retained-intron pipeline."""

from __future__ import annotations

import csv
import json
import os
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Mapping, Sequence

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "RI"
SHA256_NOT_COMPUTED = "not_computed"
OVERWRITABLE_STAGE_ID = "S1"
OVERWRITABLE_STAGE_NAME = "01_event_transcript"
STAGE_SCRIPT_ROOT = Path(__file__).resolve().parent
PIPELINE_ROOT = STAGE_SCRIPT_ROOT.parent
PROJECT_ROOT = PIPELINE_ROOT.parents[2]
DEFAULT_OUTPUT_ROOT = PROJECT_ROOT / "02_publication_mainline" / "03b_RI"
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
# =============================================================================


def output_root() -> Path:
    return Path(os.environ.get("RI_PIPELINE_OUTPUT_ROOT", str(DEFAULT_OUTPUT_ROOT))).resolve()


def stage_root(stage_directory: str) -> Path:
    return output_root() / stage_directory


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def run_id(stage_id: str) -> str:
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    return f"{timestamp}_ri_{stage_id.lower()}_{os.getpid()}"


def read_tsv(path: Path) -> list[dict[str, str]]:
    required = Path(path)
    if not required.is_file():
        raise FileNotFoundError(f"Required TSV not found: {required}")
    with required.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_tsv_header(path: Path) -> tuple[str, ...]:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        return tuple(next(csv.reader(handle, delimiter="\t")))


def write_tsv(
    path: Path,
    rows: Sequence[Mapping[str, object]],
    columns: Sequence[str],
) -> None:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    declared = tuple(columns)
    temporary = output.with_suffix(output.suffix + ".tmp")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=declared,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="raise",
            )
            writer.writeheader()
            for row in rows:
                normalized = {column: row.get(column, "") for column in declared}
                unknown = set(row) - set(declared)
                if unknown:
                    raise ValueError(f"Undeclared columns for {output}: {sorted(unknown)}")
                writer.writerow(normalized)
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)


def count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV without header: {path}")
        return sum(1 for _line in handle)


def _artifact_path(path: Path) -> str:
    resolved = Path(path).resolve()
    root = PROJECT_ROOT.resolve()
    return (
        resolved.relative_to(root).as_posix()
        if resolved == root or root in resolved.parents
        else str(resolved)
    )


def manifest_rows(
    artifacts: Mapping[str, Path],
    current_run_id: str,
    stage_id: str,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for artifact_id, path in sorted(artifacts.items()):
        resolved = Path(path).resolve()
        if not resolved.is_file():
            raise FileNotFoundError(f"Missing declared artifact: {resolved}")
        rows.append(
            {
                "run_id": current_run_id,
                "source_id": SOURCE_ID,
                "stage_id": stage_id,
                "artifact_id": artifact_id,
                "artifact_path": _artifact_path(resolved),
                "file_size_bytes": resolved.stat().st_size,
                "row_count": (count_tsv_rows(resolved) if resolved.suffix == ".tsv" else ""),
                "sha256": SHA256_NOT_COMPUTED,
            }
        )
    return rows


def start_stage(root: Path, current_run_id: str, stage_id: str) -> None:
    stage = Path(root)
    if stage_id != OVERWRITABLE_STAGE_ID or stage.name != OVERWRITABLE_STAGE_NAME:
        raise ValueError(f"Unsafe RI stage overwrite target: {stage_id} {stage}")
    if stage.resolve().parent != output_root().resolve() or stage.is_symlink():
        raise ValueError(f"RI stage is outside its exact output root: {stage}")
    overwritten = False
    if stage.exists():
        if not stage.is_dir():
            raise ValueError(f"RI stage output target is not a directory: {stage}")
        if (stage / ".running").exists():
            raise RuntimeError(f"RI pipeline stage is already running: {stage}")
        shutil.rmtree(stage)
        overwritten = True
    stage.mkdir(parents=True)
    (stage / "logs").mkdir()
    (stage / ".running").write_text(
        json.dumps(
            {
                "run_id": current_run_id,
                "stage_id": stage_id,
                "status": "running",
                "overwrote_existing_stage": overwritten,
                "started_at_utc": utc_now(),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


def finish_stage(
    root: Path,
    current_run_id: str,
    stage_id: str,
    input_artifacts: Mapping[str, Path],
    output_artifacts: Mapping[str, Path],
    *,
    blocking_qc_status: str = "pass",
) -> None:
    stage = Path(root)
    input_manifest = stage / "logs" / "04_input_manifest.tsv"
    output_manifest = stage / "logs" / "05_output_manifest.tsv"
    write_tsv(
        input_manifest,
        manifest_rows(input_artifacts, current_run_id, stage_id),
        MANIFEST_COLUMNS,
    )
    write_tsv(
        output_manifest,
        manifest_rows(output_artifacts, current_run_id, stage_id),
        MANIFEST_COLUMNS,
    )
    (stage / ".done").write_text(
        json.dumps(
            {
                "run_id": current_run_id,
                "stage_id": stage_id,
                "status": "complete",
                "blocking_qc_status": blocking_qc_status,
                "completed_at_utc": utc_now(),
                "output_manifest_path": _artifact_path(output_manifest),
                "output_manifest_sha256": SHA256_NOT_COMPUTED,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    (stage / ".running").unlink(missing_ok=True)


def fail_stage(root: Path, current_run_id: str, stage_id: str, error: BaseException) -> None:
    stage = Path(root)
    stage.mkdir(parents=True, exist_ok=True)
    (stage / ".failed").write_text(
        json.dumps(
            {
                "run_id": current_run_id,
                "stage_id": stage_id,
                "status": "failed",
                "failed_at_utc": utc_now(),
                "error_type": type(error).__name__,
                "error_message": str(error),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    (stage / ".running").unlink(missing_ok=True)
