# Biological logic | Annotated splice junctions | S4 Reference and risk assessment
# Resolve the protein, genome and annotation files needed to trace annotated-junction
# peptides to their coding loci.
# Read the event, transcript and position keys together.
# A FASTA identifier alone cannot prove that a matching peptide crosses the candidate junction.

"""01: Local S4 paths, registries, filtered TSV reading, and atomic output."""

from __future__ import annotations

import os
from collections.abc import Mapping
from pathlib import Path

import pandas as pd

# ======================== PARAMETERS ========================
TEXT_ENCODING = "utf-8"
TSV_CHUNK_ROWS = 100_000
# ============================================================


def read_tsv(path: Path) -> pd.DataFrame:
    """Read one required UTF-8 TSV without implicit NA conversion."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"required TSV not found: {path}")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def read_filtered_tsv(
    path: Path,
    column: str,
    value: str,
    *,
    chunksize: int = TSV_CHUNK_ROWS,
) -> tuple[pd.DataFrame, int]:
    """Read one large TSV once while retaining only the requested row class."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"required TSV not found: {path}")
    selected: list[pd.DataFrame] = []
    columns: list[str] | None = None
    total_rows = 0
    for chunk in pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        chunksize=chunksize,
    ):
        if columns is None:
            columns = list(chunk.columns)
            if column not in columns:
                raise ValueError(f"TSV missing filter column {column!r}: {path}")
        total_rows += len(chunk)
        retained = chunk.loc[chunk[column].eq(value)]
        if not retained.empty:
            selected.append(retained.copy())
    if columns is None:
        columns = list(read_tsv(path).columns)
        if column not in columns:
            raise ValueError(f"TSV missing filter column {column!r}: {path}")
    frame = pd.concat(selected, ignore_index=True) if selected else pd.DataFrame(columns=columns)
    return frame, total_rows


def require_columns(table: pd.DataFrame, required: set[str], label: str) -> None:
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValueError(f"{label} missing columns: {','.join(missing)}")


def load_registry(path: Path, id_column: str) -> pd.DataFrame:
    """Load one nonempty registry with a unique nonblank identifier."""
    table = read_tsv(path)
    if id_column not in table.columns or table.empty:
        raise ValueError(f"Malformed or empty registry: {path}")
    identifiers = table[id_column].astype(str).str.strip()
    if identifiers.eq("").any() or identifiers.duplicated().any():
        raise ValueError(f"Blank or duplicate {id_column} in registry: {path}")
    return table


def registered_path(
    registry: pd.DataFrame,
    id_column: str,
    identifier: str,
    env_name: str,
) -> Path:
    """Resolve one registered reference path without checksum validation."""
    matches = registry.loc[registry[id_column].astype(str).eq(identifier)]
    if len(matches) != 1:
        raise ValueError(f"Registry must contain exactly one {identifier!r} row")
    default = Path(str(matches.iloc[0]["absolute_path"]))
    path = Path(os.environ.get(env_name, str(default))).expanduser()
    if not path.is_file():
        raise FileNotFoundError(f"Missing registered Annotated_SJ reference: {path}")
    return path.resolve()


def write_tsv_atomic(
    table: pd.DataFrame | list[Mapping[str, object]],
    output_path: Path,
) -> None:
    """Write one deterministic TSV through an atomic sibling replacement."""
    frame = table if isinstance(table, pd.DataFrame) else pd.DataFrame(table)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    try:
        frame.to_csv(
            temporary,
            sep="\t",
            index=False,
            encoding=TEXT_ENCODING,
            lineterminator="\n",
        )
        temporary.replace(output_path)
    finally:
        temporary.unlink(missing_ok=True)
