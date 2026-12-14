# Biological logic | Gene fusions | S4 Reference and risk assessment
# Write exact-match evidence and occurrence membership with their declared composite keys.
# Reconcile included and excluded HLA-I windows to the input occurrences.
# Multiple reference matches must not multiply candidate rows or change upstream
# fusion recurrence.

"""Validate, write and seal the stable Fusion S4 output package.

Manifest and completion-seal schemas are retained, but every content-digest
compatibility value is ``not_computed``. No file hash is calculated or used.
"""

from __future__ import annotations

import csv
import importlib
import json
import os
import platform
import sys
import time
import traceback as traceback_module
import uuid
from datetime import datetime, timezone
from pathlib import Path

STAGE_ROOT = Path(__file__).resolve().parent


def _load_local(filename: str, module_name: str):
    if module_name in sys.modules:
        return sys.modules[module_name]
    source_root = STAGE_ROOT.parent
    if str(source_root) not in sys.path:
        sys.path.insert(0, str(source_root))
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Fusion S4 module for {filename}")
    return module


INPUT_DATA = _load_local("01_input_data.py", "s4_risk_annotation.01_input_data")

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
STAGE_ID = "S4"
CONTENT_DIGEST_STATUS = "not_computed"
# =============================================================================

TABLE_CONTRACTS = {
    "risk_annotation": "fusion_risk_annotation",
    "candidate_membership": "fusion_candidate_membership",
    "s4_qc": "s4_qc",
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


def _require_unique_registry_keys(
    rows: list[dict[str, str]],
    fields: tuple[str, ...],
    label: str,
) -> None:
    seen: set[tuple[str, ...]] = set()
    duplicates = []
    for row in rows:
        key = tuple(row.get(field, "") for field in fields)
        if any(not value for value in key):
            raise ValueError(f"Blank {label} key: {key}")
        if key in seen:
            duplicates.append(key)
        seen.add(key)
    if duplicates:
        raise ValueError(f"Duplicate {label} keys: {duplicates[:5]}")


def _validate_contract_registries(
    contract_rows: list[dict[str, str]],
    key_rows: list[dict[str, str]],
    field_rows: list[dict[str, str]],
) -> None:
    _require_unique_registry_keys(contract_rows, ("contract_id",), "contract")
    _require_unique_registry_keys(
        key_rows,
        ("key_id", "field_ordinal"),
        "key-field ordinal",
    )
    _require_unique_registry_keys(field_rows, ("field_name",), "field dictionary")
    dictionary_fields = {row["field_name"] for row in field_rows}
    key_ids = {row["key_id"] for row in key_rows}
    missing_key_fields = sorted({row["field_name"] for row in key_rows} - dictionary_fields)
    missing_key_ids = sorted(
        {row["primary_key_id"] for row in contract_rows if row["primary_key_id"]} - key_ids
    )
    if missing_key_fields or missing_key_ids:
        raise ValueError(
            "Formal contract cross-reference failure: "
            f"missing_fields={missing_key_fields};missing_keys={missing_key_ids}"
        )
    for key_id in key_ids:
        ordinals = sorted(int(row["field_ordinal"]) for row in key_rows if row["key_id"] == key_id)
        if ordinals != list(range(1, len(ordinals) + 1)):
            raise ValueError(f"Non-contiguous key ordinals for {key_id}: {ordinals}")


def validate_output_contracts(
    project_root: Path,
    tables: dict[str, list[dict[str, object]]],
    columns: dict[str, tuple[str, ...]],
) -> None:
    """Validate registered columns and formal primary keys for all S4 tables."""
    from scripts.step_01_discovery.shared.table_keys import table_keys

    contract_rows, key_rows, field_rows = table_keys(annotated=False)
    _validate_contract_registries(contract_rows, key_rows, field_rows)
    registered_fields = {row["field_name"] for row in field_rows}

    for artifact_id, contract_id in TABLE_CONTRACTS.items():
        declared = columns[artifact_id]
        duplicate_columns = sorted({column for column in declared if declared.count(column) > 1})
        unregistered = sorted(set(declared) - registered_fields)
        if duplicate_columns or unregistered:
            raise ValueError(
                f"Formal column contract failure for {contract_id}: "
                f"duplicates={duplicate_columns};unregistered={unregistered}"
            )
        matches = [row for row in contract_rows if row["contract_id"] == contract_id]
        if len(matches) != 1:
            raise ValueError(f"Expected one formal contract row for {contract_id}")
        primary_key_id = matches[0]["primary_key_id"]
        requirements = sorted(
            (
                int(row["field_ordinal"]),
                row["field_name"],
                row["required"],
            )
            for row in key_rows
            if row["key_id"] == primary_key_id
        )
        if not requirements:
            raise ValueError(f"Missing formal key definition: {primary_key_id}")
        key_fields = tuple(field for _, field, _ in requirements)
        missing_key_fields = sorted(set(key_fields) - set(declared))
        if missing_key_fields:
            raise ValueError(
                f"Formal key schema failure for {contract_id}: missing={missing_key_fields}"
            )
        required_fields = {field for _, field, required in requirements if required == "true"}
        seen: set[tuple[str, ...]] = set()
        for row_number, row in enumerate(tables[artifact_id], start=1):
            key = tuple(str(row.get(field, "")).strip() for field in key_fields)
            if any(not str(row.get(field, "")).strip() for field in required_fields):
                raise ValueError(
                    f"Blank formal key at {contract_id} row {row_number}: "
                    f"{dict(zip(key_fields, key))}"
                )
            if key in seen:
                raise ValueError(
                    f"Duplicate formal key at {contract_id} row {row_number}: "
                    f"{dict(zip(key_fields, key))}"
                )
            seen.add(key)


def write_tsv_atomic(
    path: Path,
    rows: list[dict[str, object]],
    columns: tuple[str, ...] | list[str] | None = None,
) -> None:
    """Atomically replace one stable UTF-8/LF TSV."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if columns is None:
        ordered: list[str] = []
        seen: set[str] = set()
        for row in rows:
            for key in row:
                if key not in seen:
                    seen.add(key)
                    ordered.append(key)
        columns = ordered
    columns = tuple(columns)
    if not columns:
        raise ValueError(f"Cannot write table without declared columns: {path}")
    unknown = sorted({key for row in rows for key in row} - set(columns))
    if unknown:
        raise ValueError(f"Rows contain undeclared columns for {path}: {unknown}")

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


def manifest_rows(
    project_root: Path,
    artifacts: dict[str, Path],
    run_id: str,
) -> list[dict[str, object]]:
    """Describe declared artifacts without reading their contents for hashes."""
    root = Path(project_root).resolve()
    rows = []
    for artifact_id, path in sorted(artifacts.items()):
        resolved = Path(path).resolve()
        if not resolved.is_file():
            raise FileNotFoundError(f"Missing declared artifact {artifact_id}: {resolved}")
        relative = (
            resolved.relative_to(root).as_posix() if root in resolved.parents else str(resolved)
        )
        rows.append(
            {
                "run_id": run_id,
                "source_id": SOURCE_ID,
                "stage_id": STAGE_ID,
                "artifact_id": artifact_id,
                "artifact_path": relative,
                "file_size_bytes": resolved.stat().st_size,
                "row_count": (
                    INPUT_DATA.count_tsv_rows(resolved) if resolved.suffix == ".tsv" else ""
                ),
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
    output_paths: dict[str, Path],
    counts: dict[str, int],
    count_flow: list[dict[str, object]],
) -> None:
    """Write the unchanged six-file S4 evidence package without hashes."""
    ended = time.time()
    log_root = Path(stage_root) / "logs"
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
            **counts,
        }
    ]
    warnings = [
        {
            "run_id": run_id,
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "step_id": "risk_annotation",
            "warning_code": "risk_evidence_not_safety_proof",
            "warning_message": (
                "absence of exact self/normal matches is a risk annotation, "
                "not proof of safety, presentation, or immunogenicity"
            ),
        }
    ]
    write_tsv_atomic(log_root / "01_run_metrics.tsv", metrics)
    write_tsv_atomic(log_root / "02_record_count_flow.tsv", count_flow)
    write_tsv_atomic(log_root / "03_warnings.tsv", warnings)
    write_tsv_atomic(
        log_root / "04_input_manifest.tsv",
        manifest_rows(project_root, input_paths, run_id),
        MANIFEST_COLUMNS,
    )
    write_tsv_atomic(
        log_root / "05_output_manifest.tsv",
        manifest_rows(project_root, output_paths, run_id),
        MANIFEST_COLUMNS,
    )
    (log_root / "stage.log").write_text(
        f"run_id={run_id}\nstage_id={STAGE_ID}\nstatus=complete\n"
        f"elapsed_seconds={ended - started_at_epoch:.6f}\n",
        encoding="utf-8",
        newline="\n",
    )


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _write_json_atomic(path: Path, payload: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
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


def start_stage(stage_root: Path, run_id: str) -> dict[str, object]:
    """Create the S4 running marker immediately before publishing outputs."""
    stage_root = Path(stage_root)
    stage_root.mkdir(parents=True, exist_ok=True)
    running = stage_root / ".running"
    failed = stage_root / ".failed"
    done = stage_root / ".done"
    if running.exists():
        raise RuntimeError(f"Existing running marker blocks stage: {running}")
    failed.unlink(missing_ok=True)
    done.unlink(missing_ok=True)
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
    return {
        "run_id": run_id,
        "owner_pid": os.getpid(),
        "started_monotonic": time.monotonic(),
        "running": running,
        "failed": failed,
        "done": done,
    }


def complete_stage(state: dict[str, object]) -> None:
    """Publish the completion seal after all output and QC checks pass."""
    _write_json_atomic(
        Path(state["done"]),
        {
            "run_id": state["run_id"],
            "stage_id": STAGE_ID,
            "status": "complete",
            "completed_at_utc": utc_now(),
            "output_manifest_sha256": CONTENT_DIGEST_STATUS,
            "blocking_qc_status": "pass",
        },
    )
    Path(state["running"]).unlink(missing_ok=True)


def fail_stage(state: dict[str, object], error: BaseException) -> None:
    """Write explicit failure evidence and remove incomplete success state."""
    _write_json_atomic(
        Path(state["failed"]),
        {
            "run_id": state["run_id"],
            "stage_id": STAGE_ID,
            "owner_pid": state["owner_pid"],
            "status": "failed",
            "failed_at_utc": utc_now(),
            "error_type": type(error).__name__,
            "error_message": str(error),
            "signal": "",
            "termination_origin": "python_exception",
            "elapsed_seconds": round(
                max(0.0, time.monotonic() - float(state["started_monotonic"])),
                6,
            ),
            "traceback": "".join(
                traceback_module.format_exception(type(error), error, error.__traceback__)
            ),
        },
    )
    Path(state["done"]).unlink(missing_ok=True)
    Path(state["running"]).unlink(missing_ok=True)
