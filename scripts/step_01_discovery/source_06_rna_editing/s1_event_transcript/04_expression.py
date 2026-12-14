# Biological logic | RNA editing | S1 Event and transcript interpretation
# Resolve each candidate transcript in tumor RSEM results for the site's carriers.
# At least one carrier with TPM ≥1 supports expression.
# The separate recurrent-expression flag requires at least half the carriers.
# Preserve the number of resolved measurements alongside the expression denominator.

"""Resolve versioned tumor RSEM TPM evidence for Editing event carriers."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Mapping

# =============================================================================
# Parameters
# =============================================================================
RSEM_FIELDS = (
    "transcript_id",
    "gene_id",
    "length",
    "effective_length",
    "expected_count",
    "TPM",
    "FPKM",
    "IsoPct",
)
NUMERIC_FIELDS = (
    "length",
    "effective_length",
    "expected_count",
    "TPM",
    "FPKM",
    "IsoPct",
)
RSEM_SUFFIX = "_COmics_Tumor.isoforms.results"
# =============================================================================


def load_rsem_tpm(path: Path) -> dict[str, float]:
    """Load one exact-schema RSEM table as normalized transcript-to-TPM values."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty RSEM result: {path}")
    output: dict[str, float] = {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != RSEM_FIELDS:
            raise ValueError(f"RSEM result has unexpected schema: {path}")
        row_count = 0
        for row_count, row in enumerate(reader, start=1):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"RSEM row width differs from header: {path}")
            raw_transcript = str(row["transcript_id"]).strip()
            transcript = raw_transcript.split("_", 1)[0]
            if not transcript:
                raise ValueError(f"Blank normalized RSEM transcript: {path}")
            if transcript in output:
                raise ValueError(f"Duplicate normalized RSEM transcript: {transcript}")
            for field in NUMERIC_FIELDS:
                value = float(row[field])
                if not math.isfinite(value) or value < 0:
                    raise ValueError(f"Invalid nonnegative RSEM {field}: {path};{transcript}")
            output[transcript] = float(row["TPM"])
    if not row_count:
        raise ValueError(f"RSEM result has no transcript rows: {path}")
    return output


def build_rsem_tpm_index(
    values: Mapping[str, float],
) -> dict[str, float | None]:
    """Index unique stable ENST fallbacks without repeated full-table scans."""
    grouped: dict[str, list[float]] = {}
    for transcript, value in values.items():
        stable = str(transcript).split(".", 1)[0]
        grouped.setdefault(stable, []).append(float(value))
    return {
        stable: members[0] if len(members) == 1 else None for stable, members in grouped.items()
    }


def resolve_rsem_tpm(
    transcript: str,
    values: Mapping[str, float],
    stable_index: Mapping[str, float | None],
) -> float | None:
    """Resolve exact versioned ENST first, then one unambiguous stable ENST."""
    if transcript in values:
        return float(values[transcript])
    return stable_index.get(str(transcript).split(".", 1)[0])


def rsem_path_for_sample(sample: str, rsem_input: Path | Mapping[str, Path]) -> Path:
    """Resolve an explicit paired-manifest path or the existing RSEM directory."""
    if isinstance(rsem_input, Mapping):
        if sample not in rsem_input:
            raise ValueError("Paired manifest has no tumor_tpm_path for a carrier")
        return rsem_input[sample]
    return Path(rsem_input) / f"{sample}{RSEM_SUFFIX}"


def summarize_expression(
    transcript_id: str,
    samples: set[str],
    rsem_root: Path | Mapping[str, Path],
    expression_min: float,
    recurrent_fraction: float,
    rsem_cache: dict[str, dict[str, float]],
    stable_cache: dict[str, dict[str, float | None]],
) -> dict[str, object]:
    """Summarize transcript expression across unique carriers of one S0 site."""
    if not samples:
        raise ValueError(f"Editing site has no RNA carrier samples: {transcript_id}")
    if expression_min < 0 or not 0 < recurrent_fraction <= 1:
        raise ValueError("Invalid Editing expression thresholds")
    tpms: list[float] = []
    resolved_tpms = 0
    for sample in sorted(samples):
        if sample not in rsem_cache:
            path = rsem_path_for_sample(sample, rsem_root)
            rsem_cache[sample] = load_rsem_tpm(path)
            stable_cache[sample] = build_rsem_tpm_index(rsem_cache[sample])
        value = resolve_rsem_tpm(
            transcript_id,
            rsem_cache[sample],
            stable_cache[sample],
        )
        if value is not None:
            resolved_tpms += 1
        tpms.append(float(value) if value is not None else 0.0)
    n_expressed = sum(value >= expression_min for value in tpms)
    return {
        "n_expression_evaluable": len(tpms),
        "n_expression_tpm_resolved": resolved_tpms,
        "n_expression_positive": n_expressed,
        "expression_supported": n_expressed > 0,
        "recurrently_expressed_transcript": (n_expressed / len(tpms) >= recurrent_fraction),
    }
