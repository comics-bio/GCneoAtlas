# Biological logic | SNVs and indels | S4 Reference and risk assessment
# Search the configured human FASTA sequences for exact, contiguous amino acid
# matches to the candidate set.
# Retain match counts and reference identifiers.
# Leucine and isoleucine remain distinct and a missing search result must not count
# as a confirmed nonmatch.

"""Screen candidate peptides against human FASTA records by exact AA match."""

from __future__ import annotations

import gzip
import re
from pathlib import Path

import ahocorasick
from Bio import SeqIO

# =============================================================================
# Parameters
# =============================================================================
MAX_MATCH_IDS = 10
# =============================================================================


def _parse_uniprot_header(record_id: str, description: str) -> tuple[str, str, str]:
    parts = record_id.split("|")
    accession = parts[1] if len(parts) >= 2 else record_id
    gene_match = re.search(r"\bGN=([^\s]+)", description)
    gene_symbol = gene_match.group(1) if gene_match else ""
    return record_id, accession, gene_symbol


def _automaton(peptides: set[str]) -> ahocorasick.Automaton:
    automaton = ahocorasick.Automaton()
    for peptide in sorted(peptides):
        automaton.add_word(peptide, peptide)
    automaton.make_automaton()
    return automaton


def screen_peptides_against_proteome(
    peptides: set[str],
    fasta_paths: list[Path] | tuple[Path, ...],
    max_match_ids: int = MAX_MATCH_IDS,
    *,
    reference_format: str = "uniprot",
    statistics: dict | None = None,
) -> dict[str, dict[str, object]]:
    """Count matching FASTA records and retain up to ten trace identifiers."""
    clean_peptides = {str(peptide).strip().upper() for peptide in peptides if str(peptide).strip()}
    if reference_format not in {"uniprot", "gencode"}:
        raise ValueError(f"Unsupported FASTA header format: {reference_format}")
    if statistics is not None:
        statistics["n_reference_records_scanned"] = 0
    matches: dict[str, dict[str, object]] = {
        peptide: {
            "match_count": 0,
            "accessions": [],
            "gene_symbols": [],
            "record_ids": [],
        }
        for peptide in sorted(clean_peptides)
    }
    if not clean_peptides:
        return matches
    missing = [str(path) for path in fasta_paths if not Path(path).is_file()]
    if missing:
        raise FileNotFoundError(f"Missing human proteome FASTA files: {missing}")
    if max_match_ids < 1:
        raise ValueError("max_match_ids must be positive")

    automaton = _automaton(clean_peptides)
    for fasta_path in fasta_paths:
        fasta_path = Path(fasta_path)
        opener = gzip.open if fasta_path.suffix == ".gz" else open
        record_count = 0
        with opener(fasta_path, "rt", encoding="utf-8", errors="ignore") as handle:
            for record in SeqIO.parse(handle, "fasta"):
                record_count += 1
                sequence = str(record.seq).strip().upper()
                if not str(record.id).strip() or not sequence:
                    raise ValueError(
                        f"Blank FASTA identifier/sequence: {fasta_path};record={record_count}"
                    )
                if reference_format == "gencode":
                    fields = record.id.split("|")
                    if len(fields) < 7:
                        raise ValueError(f"Incomplete GENCODE translation header: {record.id}")
                    record_id, accession, gene_symbol = record.id, fields[1], fields[6]
                else:
                    record_id, accession, gene_symbol = _parse_uniprot_header(
                        str(record.id), str(record.description)
                    )
                found_in_record = {peptide for _, peptide in automaton.iter(sequence)}
                for peptide in found_in_record:
                    summary = matches[peptide]
                    summary["match_count"] = int(summary["match_count"]) + 1
                    for field, value in (
                        ("record_ids", record_id),
                        ("accessions", accession),
                        ("gene_symbols", gene_symbol),
                    ):
                        values = summary[field]
                        if value and len(values) < max_match_ids and value not in values:
                            values.append(value)
        if record_count == 0:
            raise ValueError(f"Human proteome FASTA has no records: {fasta_path}")
        if statistics is not None:
            statistics["n_reference_records_scanned"] += record_count
    return matches
