# Biological logic | Gene fusions | S1 Event and transcript interpretation
# Reconcile the accepted transcript pairs, rejected source records and localization annotations.
# The same recurrent fusion can support more than one transcript pair.
# Validate the declared keys and verify complete accounting at the source-record level.

"""Validate, write and seal the stable Fusion S1 output package.

Hash values are generated only for compatibility with the existing manifest
and downstream seal schema. This module does not use hashes to admit or reject
S1 inputs.
"""

from __future__ import annotations

import csv
import hashlib
import importlib
import json
import os
import platform
import time
import traceback as traceback_module
import uuid
from datetime import datetime, timezone
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
STAGE_ID = "S1"
# =============================================================================

INPUT_DATA = importlib.import_module("01_input_data")

QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)

TABLE_CONTRACTS = {
    "event_transcript_master": "fusion_event_transcript_master",
    "transcript_selection_audit": "transcript_selection_audit",
    "event_subcellular_location": "fusion_event_subcellular_location",
    "s1_qc": "s1_qc",
}


def _require_unique_registry_keys(
    rows: list[dict[str, str]],
    fields: tuple[str, ...],
    label: str,
) -> None:
    """Fail on blank or duplicate machine-readable registry keys."""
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
    """Cross-validate the same three formal registries used before refactoring."""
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


def utc_now() -> str:
    """Return one timezone-explicit UTC timestamp."""
    return datetime.now(timezone.utc).isoformat()


def build_qc(
    master: list[dict[str, object]],
    audit: list[dict[str, object]],
    locations: list[dict[str, object]],
    partition: dict[str, int],
) -> list[dict[str, object]]:
    """Build lightweight QC beside the biological step being checked."""
    unresolved_partner_relations = sum(
        int(row["source_record_count"]) for row in audit if row["transcript_id"] == "unresolved"
    )
    annotated_locations = sum(
        row["subcellular_location_status"] == "annotated" for row in locations
    )
    return [
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": check_id,
            "status": status,
            "observed_value": observed,
            "detail": detail,
        }
        for check_id, status, observed, detail in (
            (
                "shared_events_have_explicit_transcript_audit",
                "pass",
                len({row["event_id"] for row in audit}),
                "all shared events are represented even when one partner transcript is unresolved",
            ),
            (
                "paired_transcript_relations_unique",
                "pass",
                len(master),
                "one row per event plus 5prime and 3prime partner identity pair; "
                "each side is a versioned ENST or explicit intergenic sentinel",
            ),
            (
                "shared_source_records_partitioned",
                (
                    "pass"
                    if partition["n_pass"] + partition["n_fail"] == partition["n_input"]
                    else "fail"
                ),
                (
                    f"input={partition['n_input']};pass={partition['n_pass']};"
                    f"fail={partition['n_fail']}"
                ),
                "every source record admitted by the S0 shared-event gate either "
                "contributes one paired-transcript relation or is explicitly "
                "represented by the transcript audit",
            ),
            (
                "unresolved_partner_transcripts_explicit",
                "pass",
                unresolved_partner_relations,
                "missing or version-mismatched caller transcript partner relations "
                "do not enter sequence reconstruction; a caller-declared intergenic "
                "partner remains explicit",
            ),
            (
                "partner_gene_localization_complete",
                "pass",
                len(locations),
                "each shared event partner has reviewed-human annotation or an "
                "explicit not_annotated row",
            ),
            (
                "localization_evidence_boundary",
                "warn" if annotated_locations != len(locations) else "pass",
                annotated_locations,
                "gene-level annotation does not prove fusion-protein surface accessibility",
            ),
        )
    ]


def validate_output_contracts(
    project_root: Path,
    tables: dict[str, list[dict[str, object]]],
    columns: dict[str, tuple[str, ...]],
) -> None:
    """Validate registered columns and formal primary keys for four S1 tables."""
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


def file_content_sha256(path: Path, chunk_bytes: int = 1024 * 1024) -> str:
    """Generate a compatibility digest without using it as an admission gate."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_bytes), b""):
            digest.update(chunk)
    return digest.hexdigest()


def manifest_rows(
    project_root: Path,
    artifacts: dict[str, Path],
    run_id: str,
) -> list[dict[str, object]]:
    """Describe the existing formal artifact set in stable order."""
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
                "sha256": file_content_sha256(resolved),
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
    warnings: list[dict[str, object]],
) -> None:
    """Write the unchanged six-file S1 evidence package."""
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
    write_tsv_atomic(log_root / "01_run_metrics.tsv", metrics)
    write_tsv_atomic(log_root / "02_record_count_flow.tsv", count_flow)
    write_tsv_atomic(log_root / "03_warnings.tsv", warnings)
    write_tsv_atomic(
        log_root / "04_input_manifest.tsv",
        manifest_rows(project_root, input_paths, run_id),
    )
    write_tsv_atomic(
        log_root / "05_output_manifest.tsv",
        manifest_rows(project_root, output_paths, run_id),
    )
    (log_root / "stage.log").write_text(
        f"run_id={run_id}\nstage_id={STAGE_ID}\nstatus=complete\n"
        f"elapsed_seconds={ended - started_at_epoch:.6f}\n",
        encoding="utf-8",
        newline="\n",
    )


def _write_json_atomic(path: Path, payload: dict[str, object]) -> None:
    """Atomically write one stage-state JSON document."""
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
    """Create the S1 running marker before any formal output is replaced."""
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
        "running": running,
        "failed": failed,
        "done": done,
    }


def complete_stage(state: dict[str, object], payload: dict[str, object]) -> None:
    """Publish the completion seal after output and QC validation."""
    _write_json_atomic(
        Path(state["done"]),
        {
            "run_id": state["run_id"],
            "stage_id": STAGE_ID,
            "status": "complete",
            "completed_at_utc": utc_now(),
            **payload,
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
            "status": "failed",
            "failed_at_utc": utc_now(),
            "error_type": type(error).__name__,
            "error_message": str(error),
            "traceback": "".join(
                traceback_module.format_exception(
                    type(error),
                    error,
                    error.__traceback__,
                )
            ),
        },
    )
    Path(state["done"]).unlink(missing_ok=True)
    Path(state["running"]).unlink(missing_ok=True)
