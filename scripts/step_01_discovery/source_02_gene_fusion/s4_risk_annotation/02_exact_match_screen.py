# Biological logic | Gene fusions | S4 Reference and risk assessment
# Search each supplied FASTA for exact candidate strings in the appropriate alphabet.
# A protein match answers whether the same amino acid sequence exists, while a transcript match
# concerns the specific coding nucleotide sequence.
# Keep those results separately attributable.

"""Screen exact peptide and coding-NT queries against registered FASTA files."""

from __future__ import annotations

import gzip
from pathlib import Path

import ahocorasick
import pandas as pd

# =============================================================================
# Parameters
# =============================================================================
MAX_MATCH_RECORD_IDS = 50
VALID_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
VALID_NT = frozenset("ACGT")
# =============================================================================

MATCH_AUDIT_COLUMNS = (
    "query_type",
    "query_sequence",
    "n_exact_occurrences",
    "n_reference_records",
    "matched_record_ids",
)


def open_text(path: Path):
    """Open plain or gzip-compressed FASTA text."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return Path(path).open("r", encoding="utf-8", errors="replace")


def read_fasta_records(path: Path):
    """Yield one uppercase, nonempty sequence per well-formed FASTA record."""
    header = ""
    chunks: list[str] = []
    with open_text(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if not line[1:].strip():
                    raise ValueError(f"Blank FASTA header at {path}:{line_number}")
                if header:
                    sequence = "".join(chunks).upper()
                    if not sequence:
                        raise ValueError(f"Blank FASTA sequence for {header}: {path}")
                    yield header.split()[0], sequence
                header, chunks = line[1:], []
            else:
                if not header:
                    raise ValueError(
                        f"FASTA sequence precedes first header at {path}:{line_number}"
                    )
                chunks.append(line)
        if not header:
            raise ValueError(f"FASTA contains no records: {path}")
        sequence = "".join(chunks).upper()
        if not sequence:
            raise ValueError(f"Blank FASTA sequence for {header}: {path}")
        yield header.split()[0], sequence


def normalize_query(query: object) -> str:
    return str(query).strip().upper()


def _validated_queries(queries: set[str], query_type: str) -> list[str]:
    if query_type not in {"aa", "nt"}:
        raise ValueError(f"unsupported query type: {query_type}")
    raw = [normalize_query(query) for query in queries]
    if any(not query for query in raw):
        raise ValueError(f"blank {query_type} exact-match query")
    if len(raw) != len(set(raw)):
        raise ValueError(f"duplicate normalized {query_type} exact-match query")
    normalized = sorted(raw)
    alphabet = VALID_AA if query_type == "aa" else VALID_NT
    invalid = [query for query in normalized if not set(query) <= alphabet]
    if query_type == "nt":
        invalid.extend(query for query in normalized if len(query) % 3 != 0)
    invalid = sorted(set(invalid))
    if invalid:
        raise ValueError(f"invalid {query_type} exact-match queries: {invalid[:5]}")
    return normalized


def screen_exact_queries(
    queries: set[str],
    fasta_paths: tuple[Path, ...],
    query_type: str,
    statistics: dict | None = None,
) -> pd.DataFrame:
    """Screen every validated query against all registered FASTA records."""
    missing = [
        Path(path)
        for path in fasta_paths
        if not Path(path).is_file() or Path(path).stat().st_size == 0
    ]
    if missing:
        raise FileNotFoundError("registered FASTA files missing: " + ";".join(map(str, missing)))
    normalized = _validated_queries(queries, query_type)
    if statistics is not None:
        statistics["n_reference_records_scanned"] = 0
    if not normalized:
        return pd.DataFrame(columns=MATCH_AUDIT_COLUMNS)

    automaton = ahocorasick.Automaton()
    for query in normalized:
        automaton.add_word(query, query)
    automaton.make_automaton()
    occurrences = {query: 0 for query in normalized}
    record_ids: dict[str, set[str]] = {query: set() for query in normalized}
    for fasta_path in fasta_paths:
        for record_id, sequence in read_fasta_records(Path(fasta_path)):
            if statistics is not None:
                statistics["n_reference_records_scanned"] += 1
            matched_in_record: set[str] = set()
            for _, query in automaton.iter(sequence):
                occurrences[query] += 1
                matched_in_record.add(query)
            for query in matched_in_record:
                record_ids[query].add(record_id)

    return pd.DataFrame(
        [
            {
                "query_type": query_type,
                "query_sequence": query,
                "n_exact_occurrences": occurrences[query],
                "n_reference_records": len(record_ids[query]),
                "matched_record_ids": ";".join(sorted(record_ids[query])[:MAX_MATCH_RECORD_IDS]),
            }
            for query in normalized
        ],
        columns=MATCH_AUDIT_COLUMNS,
    )
