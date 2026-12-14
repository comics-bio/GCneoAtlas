# Biological logic | Annotated splice junctions | S0 Event frequency
# Validate the coordinates and strand used to identify an annotated junction before
# linking it to its reference genes.
# Keep a genomic junction distinct from a gene-specific lineage so two valid gene assignments
# remain separately traceable.

"""01: Deterministic Annotated_SJ S0 identifiers and tabular I/O."""

from __future__ import annotations

import json
import os
from collections.abc import Mapping
from pathlib import Path

import pandas as pd


# ======================== PARAMETERS ========================
TEXT_ENCODING = "utf-8"
VECTOR_TSV_BATCH_ROWS = 250_000
INTERNAL_RUN_MODE_ENV = "ANNOTATED_SJ_INTERNAL_RUN_MODE"
ALLOWED_RUN_MODES = {"check", "plan_only", "execute"}
REFERENCE_BUILD = "GRCh38"
STRAND_WORD = {"+": "plus", "-": "minus"}
# ============================================================


def resolve_run_mode(
    default_mode: str,
    environ: Mapping[str, str] | None = None,
) -> str:
    """Resolve a validated internal execute override without CLI arguments."""
    if default_mode not in ALLOWED_RUN_MODES:
        raise ValueError(f"unsupported default run mode: {default_mode}")
    runtime_environ = os.environ if environ is None else environ
    internal_mode = runtime_environ.get(INTERNAL_RUN_MODE_ENV, "")
    if not internal_mode:
        return default_mode
    if internal_mode != "execute":
        raise ValueError(f"unsupported internal run mode: {internal_mode}")
    return internal_mode


def read_tsv(path: Path) -> pd.DataFrame:
    """Read a required UTF-8 TSV without implicit NA conversion."""
    if not path.is_file():
        raise FileNotFoundError(f"required TSV not found: {path}")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def require_columns(
    table: pd.DataFrame,
    required: set[str],
    label: str,
) -> None:
    """Raise a clear error when a table lacks required columns."""
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValueError(f"{label} missing columns: {','.join(missing)}")


def _require_ascii(value: object, label: str) -> str:
    """Return normalized ASCII text or reject unstable machine-ID input."""
    text = "" if value is None else str(value).strip()
    if not text:
        raise ValueError(f"{label} must be nonblank")
    if not text.isascii():
        raise ValueError(f"{label} must use ASCII characters")
    return text


def _validate_junction_coordinates(
    chromosome: str,
    intron_start_1based: int,
    intron_end_1based: int,
    strand: str,
) -> tuple[str, int, int, str]:
    """Validate the frozen 1-based inclusive intron coordinate contract."""
    chromosome = _require_ascii(chromosome, "chromosome")
    if not chromosome.startswith("chr"):
        raise ValueError("chromosome must use the frozen chr namespace")
    start = int(intron_start_1based)
    end = int(intron_end_1based)
    if start < 1 or end < start:
        raise ValueError("intron coordinates must be positive and ascending")
    if strand not in STRAND_WORD:
        raise ValueError("strand must be + or -")
    return chromosome, start, end, strand


def build_neo_sj_id(
    chromosome: str,
    intron_start_1based: int,
    intron_end_1based: int,
    strand: str,
) -> str:
    """Build the formal machine-readable neo-SJ identifier."""
    chromosome, start, end, strand = _validate_junction_coordinates(
        chromosome,
        intron_start_1based,
        intron_end_1based,
        strand,
    )
    return f"NSJ_{REFERENCE_BUILD}_{chromosome}_{start}_{end}_{STRAND_WORD[strand]}"


def build_neo_sj_gene_lineage_id(neo_sj_id: str, canonical_gene_id: str) -> str:
    """Build a stable event-gene lineage identifier without collapsing genes."""
    event_id = _require_ascii(neo_sj_id, "neo-SJ ID")
    gene_id = _require_ascii(canonical_gene_id, "canonical gene ID")
    return f"{event_id}__{gene_id}"


def write_tsv_atomic(table: pd.DataFrame, output_path: Path) -> None:
    """Write a TSV to a temporary sibling and atomically replace the target."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    try:
        if len(table) >= VECTOR_TSV_BATCH_ROWS:
            from importlib import import_module

            writer = import_module("15_cohort_subset_cache").write_tsv_batch
            for start in range(0, len(table), VECTOR_TSV_BATCH_ROWS):
                writer(
                    table.iloc[start : start + VECTOR_TSV_BATCH_ROWS], temporary, append=start > 0
                )
        else:
            table.to_csv(
                temporary, sep="\t", index=False, encoding=TEXT_ENCODING, lineterminator="\n"
            )
        temporary.replace(output_path)
        print(
            json.dumps(
                {
                    "action": "OUTPUT_WRITTEN",
                    "path": str(output_path),
                    "rows": len(table),
                    "bytes": output_path.stat().st_size,
                }
            ),
            flush=True,
        )
    finally:
        if temporary.exists():
            temporary.unlink()


def write_json_atomic(
    payload: Mapping[str, object],
    output_path: Path,
) -> None:
    """Write a deterministic JSON object through an atomic replacement."""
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


def write_done_marker(
    marker_path: Path,
    payload: Mapping[str, object],
) -> None:
    """Write an atomic completion marker after stage QC passes."""
    write_json_atomic(payload, marker_path)
