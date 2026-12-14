# Biological logic | Annotated splice junctions | S0 Event frequency
# Retrieve the GTF and reference files required for annotated splice-junction calling
# by their exact identifiers.
# Check each path before using the carrier annotation.
# An unavailable GTF is not evidence that a junction is unannotated.

"""02: Resolve registered Annotated_SJ S0 inputs without checksum admission."""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd


def load_registry(path: Path, id_column: str) -> pd.DataFrame:
    """Load one nonempty registry with unique nonblank identifiers."""
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if id_column not in table.columns or table.empty:
        raise ValueError(f"Malformed or empty registry: {path}")
    if table[id_column].str.strip().eq("").any() or table[id_column].duplicated().any():
        raise ValueError(f"Blank or duplicate {id_column} in registry: {path}")
    return table


def registered_path(
    registry: pd.DataFrame,
    id_column: str,
    identifier: str,
    env_name: str,
    *,
    directory: bool = False,
) -> Path:
    """Resolve one exact registered input path and validate its file type."""
    matches = registry.loc[registry[id_column].astype(str).eq(identifier)]
    if len(matches) != 1:
        raise ValueError(f"Registry must contain exactly one {identifier!r} row")
    default = Path(str(matches.iloc[0]["absolute_path"]))
    path = Path(os.environ.get(env_name, str(default))).expanduser()
    exists = path.is_dir() if directory else path.is_file()
    if not exists:
        kind = "directory" if directory else "file"
        raise FileNotFoundError(f"Missing registered Annotated_SJ {kind}: {path}")
    return path.resolve()
