# Biological logic | Neojunctions | S1 Event and transcript interpretation
# Preserve the gene, strand and junction coordinates in identifiers and human-readable labels.
# Resolve the exact reference paths and retain individual projection keys when writing tables.
# A display label cannot replace the underlying event and transcript identities.

"""01: S1 parameters, protected identifiers, registry paths, and atomic I/O."""

from __future__ import annotations

import hashlib
import json
import os
from datetime import datetime, timezone
from collections.abc import Iterable, Mapping
from pathlib import Path

import pandas as pd


# ======================== PARAMETERS ========================
TEXT_ENCODING = "utf-8"
STABLE_ID_HEX_LENGTH = 20
KWOK_TYPE_ORDER = (
    "ES",
    "A5.gain",
    "A5.loss",
    "A3.gain",
    "A3.loss",
    "JUNC.WITHIN.EXON",
    "JUNC.WITHIN.INTRON",
    "OTHERS",
)
S0_DEFAULT_ROOT_REL = Path("02_publication_mainline/03_splicing/02_output/00_event_frequency")
# ============================================================


def log_progress(message: str, *, log_path: Path | None = None) -> None:
    """Flush the same timestamped analysis message to terminal and stage log."""
    line = f"[{datetime.now(timezone.utc).isoformat(timespec='seconds')}] S1 {message}"
    print(line, flush=True)
    if log_path is not None:
        with Path(log_path).open("a", encoding=TEXT_ENCODING, newline="\n") as handle:
            handle.write(line + "\n")


def read_tsv(path: Path) -> pd.DataFrame:
    """Read one required UTF-8 TSV without implicit NA conversion."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"required TSV not found: {path}")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def require_columns(table: pd.DataFrame, required: set[str], label: str) -> None:
    """Raise a clear error when a biological input lacks required columns."""
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValueError(f"{label} missing columns: {','.join(missing)}")


def _require_ascii(value: object, label: str) -> str:
    text = "" if value is None else str(value).strip()
    if not text:
        raise ValueError(f"{label} must be nonblank")
    if not text.isascii():
        raise ValueError(f"{label} must use ASCII characters")
    return text


def stable_id(prefix: str, *parts: object) -> str:
    """Preserve the approved order-sensitive stable-ID contract.

    The digest is part of the protected biological identifier definition.  It
    is not a file checksum and is never used to validate an artifact.
    """
    normalized_prefix = _require_ascii(prefix, "stable ID prefix")
    normalized_parts = [
        _require_ascii(part, f"stable ID part {index}") for index, part in enumerate(parts, start=1)
    ]
    payload = "\x1f".join(normalized_parts)
    digest = hashlib.sha256(payload.encode(TEXT_ENCODING)).hexdigest()
    return f"{normalized_prefix}_{digest[:STABLE_ID_HEX_LENGTH]}"


def format_academic_neo_sj_label(
    gene: str,
    chromosome: str,
    intron_start_1based: int,
    intron_end_1based: int,
    strand: str,
    topology_types: Iterable[str],
) -> str:
    """Format the approved manuscript and figure neo-SJ label."""
    gene = _require_ascii(gene, "gene symbol")
    chromosome = _require_ascii(chromosome, "chromosome")
    start = int(intron_start_1based)
    end = int(intron_end_1based)
    if not chromosome.startswith("chr") or start < 1 or end < start:
        raise ValueError("invalid frozen neo-SJ coordinate")
    if strand not in {"+", "-"}:
        raise ValueError("strand must be + or -")
    type_set = {str(value) for value in topology_types}
    unknown = type_set.difference(KWOK_TYPE_ORDER)
    if unknown:
        raise ValueError(f"unknown Kwok topology: {sorted(unknown)}")
    ordered = [value for value in KWOK_TYPE_ORDER if value in type_set]
    if not ordered:
        raise ValueError("at least one Kwok topology type is required")
    return f"{gene} {chromosome}:{start:,}–{end:,} ({strand}) ({'/'.join(ordered)})"


def resolve_s0_root(project_root: Path | str) -> Path:
    """Resolve the one sealed S0 location shared by S1 inputs."""
    default = Path(project_root).resolve() / S0_DEFAULT_ROOT_REL
    configured = os.environ.get("SPLICING_S0_ROOT", "").strip()
    root = Path(configured).expanduser() if configured else default
    if not root.is_dir():
        raise FileNotFoundError(f"Missing resolved Splicing S0 directory: {root}")
    return root.resolve()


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
    """Resolve an exact registered file path without checksum validation."""
    matches = registry.loc[registry[id_column].astype(str).eq(identifier)]
    if len(matches) != 1:
        raise ValueError(f"Registry must contain exactly one {identifier!r} row")
    default = Path(str(matches.iloc[0]["absolute_path"]))
    path = Path(os.environ.get(env_name, str(default))).expanduser()
    if not path.is_file():
        raise FileNotFoundError(f"Missing registered Splicing file: {path}")
    return path.resolve()


def write_tsv_atomic(
    table: pd.DataFrame | list[Mapping[str, object]],
    output_path: Path,
) -> None:
    """Write a TSV through an atomic sibling replacement."""
    frame = table if isinstance(table, pd.DataFrame) else pd.DataFrame(table)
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
        if temporary.exists():
            temporary.unlink()


def write_json_atomic(payload: Mapping[str, object], output_path: Path) -> None:
    """Write deterministic JSON through an atomic sibling replacement."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    try:
        temporary.write_text(
            json.dumps(dict(payload), ensure_ascii=False, sort_keys=True) + "\n",
            encoding=TEXT_ENCODING,
            newline="\n",
        )
        temporary.replace(output_path)
    finally:
        if temporary.exists():
            temporary.unlink()
