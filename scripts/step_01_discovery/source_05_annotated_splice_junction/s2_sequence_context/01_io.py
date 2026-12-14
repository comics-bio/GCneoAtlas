# Biological logic | Annotated splice junctions | S2 Sequence reconstruction
# Load the native carrier projections, their exon segments and reference protein records.
# Require the translation reference to correspond to the nominated ENST.
# A protein encoded by a different transcript cannot establish the coding sequence of
# this junction.

"""01: S2 paths, tabular I/O, and selective GENCODE translation loading."""

from __future__ import annotations

import json
import os
from collections.abc import Mapping
from pathlib import Path

import pandas as pd
from Bio import SeqIO

# ======================== PARAMETERS ========================
TEXT_ENCODING = "utf-8"
S0_DEFAULT_ROOT_REL = Path("02_publication_mainline/03c_annotated_SJ/02_output/00_event_frequency")
TERMINAL_STOP = "*"
# ============================================================


def read_tsv(path: Path) -> pd.DataFrame:
    """Read one required UTF-8 TSV without implicit NA conversion."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"required TSV not found: {path}")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def require_columns(table: pd.DataFrame, required: set[str], label: str) -> None:
    """Fail clearly when a biological input lacks required fields."""
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValueError(f"{label} missing columns: {','.join(missing)}")


def resolve_s0_root(project_root: Path | str) -> Path:
    """Resolve the sealed S0 directory shared by S1 and S2."""
    default = Path(project_root).resolve() / S0_DEFAULT_ROOT_REL
    configured = os.environ.get("ANNOTATED_SJ_S0_ROOT", "").strip()
    root = Path(configured).expanduser() if configured else default
    if not root.is_dir():
        raise FileNotFoundError(f"Missing resolved Annotated_SJ S0 directory: {root}")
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
    """Resolve one exact registered file without checksum verification."""
    matches = registry.loc[registry[id_column].astype(str).eq(identifier)]
    if len(matches) != 1:
        raise ValueError(f"Registry must contain exactly one {identifier!r} row")
    default = Path(str(matches.iloc[0]["absolute_path"]))
    path = Path(os.environ.get(env_name, str(default))).expanduser()
    if not path.is_file():
        raise FileNotFoundError(f"Missing registered Annotated_SJ file: {path}")
    return path.resolve()


def load_reference_proteins(
    translation_fasta: Path,
    transcript_ids: set[str] | frozenset[str] | None = None,
) -> dict[str, str]:
    """Load only GENCODE translations needed by this S2 run.

    Both exact versioned ENST and versionless ENST keys are retained. Filtering
    before materializing sequences avoids loading the entire proteome when S1
    projected only a small transcript subset.
    """
    path = Path(translation_fasta)
    if not path.is_file():
        raise FileNotFoundError(f"required GENCODE translation FASTA not found: {path}")
    requested = None
    if transcript_ids is not None:
        requested = {
            str(transcript_id).strip()
            for transcript_id in transcript_ids
            if str(transcript_id).strip()
        }
        requested |= {value.split(".", 1)[0] for value in requested}
        if not requested:
            return {}

    proteins: dict[str, str] = {}
    with path.open("r", encoding=TEXT_ENCODING) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            transcript_fields = [
                field for field in str(record.id).split("|") if field.startswith("ENST")
            ]
            if len(transcript_fields) != 1:
                continue
            transcript_id = transcript_fields[0]
            versionless = transcript_id.split(".", 1)[0]
            if requested is not None and not ({transcript_id, versionless} & requested):
                continue
            protein = str(record.seq).rstrip(TERMINAL_STOP)
            if not protein:
                continue
            for key in (transcript_id, versionless):
                if key in proteins and proteins[key] != protein:
                    raise ValueError(f"conflicting GENCODE translations for {key}")
                proteins[key] = protein
    if requested is None and not proteins:
        raise ValueError("GENCODE translation FASTA contains no usable proteins")
    return proteins


def write_tsv_atomic(
    table: pd.DataFrame | list[Mapping[str, object]],
    output_path: Path,
) -> None:
    """Write one deterministic TSV through an atomic sibling replacement."""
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
        temporary.unlink(missing_ok=True)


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
        temporary.unlink(missing_ok=True)
