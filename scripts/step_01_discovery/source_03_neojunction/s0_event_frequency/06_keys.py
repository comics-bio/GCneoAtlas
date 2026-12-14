# Biological logic | Neojunctions | S0 Event frequency
# Derive the event key from the canonical gene, chromosome, intron bounds and strand.
# Repeated patient observations of that exact event share a key.
# Junctions with the same coordinates on opposite strands or assigned to distinct
# genes must remain separate.

"""06: Readable Splicing event keys used by the S0 output contracts."""

from __future__ import annotations

from collections.abc import Mapping

import pandas as pd


SOURCE_ID = "Splicing"


def _text(value: object) -> str:
    return "" if value is None or pd.isna(value) else str(value).strip()


def _integer(value: object, label: str) -> int:
    try:
        return int(str(value))
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid integer {label}: {value!r}") from error


def event_id_from_row(row: Mapping[str, object]) -> str:
    """Build the readable gene-ID-aware, strand-aware neo-junction event ID."""
    gene = _text(row.get("canonical_gene_name") or row.get("gene_symbol"))
    gene_id = _text(row.get("canonical_gene_id") or row.get("gene_id"))
    chromosome = _text(row.get("chromosome"))
    strand = _text(row.get("strand"))
    start = _integer(row.get("intron_start_1based"), "intron_start_1based")
    end = _integer(row.get("intron_end_1based"), "intron_end_1based")
    if (
        not gene
        or not gene_id
        or not chromosome
        or strand not in {"+", "-"}
        or start < 1
        or end < start
    ):
        raise ValueError("Cannot construct a valid Splicing event_id")
    return f"{gene} [{gene_id}] {chromosome}:{start}-{end} ({strand}, neo-junction)"
