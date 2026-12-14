# Biological logic | Gene fusions | S0 Event frequency
# Read and write the fusion tables with an explicit column order and intact text identifiers.
# Preserve the row grain and empty fields during transfer.
# Serializing repeated event IDs must not silently combine the distinct carriers or
# annotations behind them.

"""Stable UTF-8/LF tabular I/O for formal artifacts."""

from __future__ import annotations

import csv
import os
import uuid
from pathlib import Path


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a non-empty TSV with unique, nonblank columns."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Missing TSV: {path}")
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or ())
        if not fields or any(not field for field in fields) or len(fields) != len(set(fields)):
            raise ValueError(f"Malformed TSV header: {path}")
        return list(reader)


def write_tsv_atomic(
    path: Path,
    rows: list[dict[str, object]],
    columns: tuple[str, ...] | list[str] | None = None,
) -> None:
    """Atomically replace one stable TSV path using UTF-8 and LF."""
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
        if temporary.exists():
            temporary.unlink()
