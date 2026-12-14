# Biological logic | Tumor-associated isoforms | S1 Event and transcript interpretation
# Resolve the TAA branch paths and write transcript relationships with explicit
# columns and unique keys.
# Keep the overexpressed source ENST separate from the same-gene comparators so one event with
# several isoforms remains a single expression event.

"""TAA S1 paths, formal table contracts, and TSV input/output."""

from __future__ import annotations

import csv
import os
import uuid
from pathlib import Path


OUTPUT_FILENAMES = {
    "event_transcript_master": "01_event_transcript_master.tsv",
    "transcript_selection_audit": "02_transcript_selection_audit.tsv",
    "event_subcellular_location": "03_event_subcellular_location.tsv",
    "s1_qc": "04_qc.tsv",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    source = Path(path)
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty TSV: {source}")
    with source.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = tuple(reader.fieldnames or ())
        if not fields or any(not field for field in fields) or len(fields) != len(set(fields)):
            raise ValueError(f"Malformed TSV header: {source}")
        return list(reader)


def validate_table(
    rows: list[dict[str, object]],
    columns: tuple[str, ...] | list[str],
    key_fields: tuple[str, ...],
    *,
    label: str,
) -> None:
    """Validate one locally declared S1 schema and deterministic primary key."""
    declared = tuple(columns)
    if not declared or len(declared) != len(set(declared)):
        raise ValueError(f"Invalid local S1 schema for {label}")
    if any(field not in declared for field in key_fields):
        raise ValueError(f"S1 key fields are absent from {label} schema")
    expected = set(declared)
    seen: set[tuple[str, ...]] = set()
    for row_number, row in enumerate(rows, start=2):
        if set(row) != expected:
            raise ValueError(
                f"S1 {label} schema mismatch at row {row_number}: "
                f"missing={sorted(expected - set(row))};extra={sorted(set(row) - expected)}"
            )
        key = tuple(str(row[field]).strip() for field in key_fields)
        if any(not value for value in key) or key in seen:
            raise ValueError(f"Blank or duplicate S1 {label} key at row {row_number}: {key}")
        seen.add(key)


def write_tsv_atomic(
    path: Path,
    rows: list[dict[str, object]],
    columns: tuple[str, ...] | list[str],
) -> None:
    destination = Path(path)
    declared = tuple(columns)
    if not declared or len(declared) != len(set(declared)):
        raise ValueError(f"Invalid declared TSV columns: {destination}")
    unknown = sorted({field for row in rows for field in row} - set(declared))
    if unknown:
        raise ValueError(f"Rows contain undeclared columns for {destination}: {unknown}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.{uuid.uuid4().hex}.tmp")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=declared,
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


def locate_project_root(anchor: Path) -> Path:
    resolved = Path(anchor).resolve()
    for candidate in (resolved, *resolved.parents):
        if (candidate / "scripts/step_01_discovery/shared/table_keys.py").is_file():
            return candidate
    raise FileNotFoundError(f"Cannot locate 02_project root from {anchor}")


def mainline_root(project_root: Path) -> Path:
    override = os.environ.get("TAA_MAINLINE_ROOT", "").strip()
    return (
        Path(override).resolve()
        if override
        else Path(project_root) / "02_publication_mainline" / "05_TAA"
    )


def output_paths(project_root: Path) -> dict[str, Path]:
    root = mainline_root(project_root) / "02_output" / "01_event_transcript"
    return {artifact_id: root / filename for artifact_id, filename in OUTPUT_FILENAMES.items()}
