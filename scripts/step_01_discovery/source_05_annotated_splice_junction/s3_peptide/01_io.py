# Biological logic | Annotated splice junctions | S3 Peptide generation
# Preserve the sequence key separately from the native transcript and junction coordinates.
# Several annotated isoforms may yield the same peptide.
# Their shared sequence must not erase which transcript carries the junction at the
# peptide position.

"""01: Local S3 tabular I/O and protected stable peptide identifiers."""

from __future__ import annotations

import hashlib
from collections.abc import Mapping
from pathlib import Path

import pandas as pd

# ======================== PARAMETERS ========================
TEXT_ENCODING = "utf-8"
STABLE_ID_HEX_LENGTH = 20
# ============================================================


def read_tsv(path: Path, usecols: tuple[str, ...] | None = None) -> pd.DataFrame:
    """Read one required UTF-8 TSV without implicit NA conversion."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"required TSV not found: {path}")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=usecols)


def _require_ascii(value: object, label: str) -> str:
    text = "" if value is None else str(value).strip()
    if not text:
        raise ValueError(f"{label} must be nonblank")
    if not text.isascii():
        raise ValueError(f"{label} must use ASCII characters")
    return text


def stable_id(prefix: str, *parts: object) -> str:
    """Preserve the frozen project identity rule; this is not an artifact hash.

    ``peptide_id`` is a protected deterministic biological identifier.  File,
    manifest, checkpoint, and output integrity hashes are intentionally absent
    from this stage.
    """
    normalized_prefix = _require_ascii(prefix, "stable ID prefix")
    normalized_parts = [
        _require_ascii(part, f"stable ID part {index}") for index, part in enumerate(parts, start=1)
    ]
    payload = "\x1f".join(normalized_parts)
    digest = hashlib.sha256(payload.encode(TEXT_ENCODING)).hexdigest()
    return f"{normalized_prefix}_{digest[:STABLE_ID_HEX_LENGTH]}"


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
