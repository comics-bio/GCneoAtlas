# Biological logic | RNA editing | S4 Reference and risk assessment
# Search human protein sequences for exact edited peptide matches and retain both matched
# reference records and hit counts.
# Search the GENCODE translations separately for the requested survivors.
# Multiple occurrences in one protein do not constitute multiple candidate peptides.

"""Count exact peptide matches in the configured human FASTA records."""

from __future__ import annotations

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from typing import Iterable

import ahocorasick
from Bio import SeqIO


def exact_self_matches(
    peptide: str,
    proteome_sequences: Iterable[str],
) -> tuple[int, int, tuple[str, ...]]:
    """Return matching-record count, overlapping-hit count and accessions."""
    target = str(peptide).strip().upper()
    if not target:
        raise ValueError("Self-match peptide is blank")
    return index_exact_self_matches((target,), proteome_sequences)[target]


def index_exact_self_matches(
    peptides: Iterable[str],
    proteome_sequences: Iterable[str],
    *,
    cores: int = 1,
) -> dict[str, tuple[int, int, tuple[str, ...]]]:
    """Index overlapping exact matches for all candidate peptide lengths.

    The first count intentionally remains a FASTA-record count for compatibility
    with the validated formal output. Repeated identical accession records count
    again there, while the returned accession tuple remains sorted and unique.
    """
    targets = {str(peptide).strip().upper() for peptide in peptides}
    if not targets or "" in targets:
        raise ValueError("Self-match peptide set contains a blank value")
    if cores < 1:
        raise ValueError("EDITING_CORES must be positive")
    sequences = tuple(proteome_sequences)
    if cores == 1 or len(sequences) < 2:
        record_counts, occurrence_counts, accessions = _scan_proteome(targets, sequences, 1)
    else:
        chunk_size = (len(sequences) + cores - 1) // cores
        offsets = range(0, len(sequences), chunk_size)
        chunks = [sequences[start : start + chunk_size] for start in offsets]
        record_counts, occurrence_counts = Counter(), Counter()
        accessions = defaultdict(set)
        with ProcessPoolExecutor(max_workers=len(chunks)) as pool:
            for records, occurrences, names in pool.map(
                _scan_proteome, repeat(targets), chunks, (start + 1 for start in offsets)
            ):
                record_counts.update(records)
                occurrence_counts.update(occurrences)
                for target, hits in names.items():
                    accessions[target].update(hits)
    return {
        target: (
            record_counts[target],
            occurrence_counts[target],
            tuple(sorted(accessions[target])),
        )
        for target in sorted(targets)
    }


def _scan_proteome(targets, sequences, first_record):
    """Count a partition with global record numbers for FASTA without accessions."""
    matcher = ahocorasick.Automaton()
    for peptide in targets:
        matcher.add_word(peptide, peptide)
    matcher.make_automaton()
    record_counts, occurrence_counts = Counter(), Counter()
    accessions = defaultdict(set)
    for index, item in enumerate(sequences, start=first_record):
        text = str(item).strip()
        accession, separator, sequence = text.partition("\t")
        if not separator:
            accession, sequence = f"proteome_{index}", text
        normalized_sequence = sequence.upper()
        matched_in_record: set[str] = set()
        for _, candidate in matcher.iter(normalized_sequence):
            occurrence_counts[candidate] += 1
            matched_in_record.add(candidate)
        for candidate in matched_in_record:
            record_counts[candidate] += 1
            accessions[candidate].add(accession)
    return record_counts, occurrence_counts, accessions


def screen_gencode_translations(peptides, fasta_path):
    """Scan every ALL-region translation; preserve I/L and overlapping hits."""
    targets = set(peptides)
    if not targets:
        return {}, 0
    if "" in targets:
        raise ValueError("Blank GENCODE query peptide")
    automaton = ahocorasick.Automaton()
    for peptide in sorted(targets):
        automaton.add_word(peptide, peptide)
    automaton.make_automaton()
    records = dict.fromkeys(targets, 0)
    positions = dict.fromkeys(targets, 0)
    accessions = {p: set() for p in targets}
    n_records = 0
    with fasta_path.open() as handle:
        for record in SeqIO.parse(handle, "fasta"):
            fields = record.id.split("|")
            if len(fields) < 7 or not record.seq:
                raise ValueError(f"Incomplete GENCODE translation record: {record.id}")
            n_records += 1
            found = set()
            for _, peptide in automaton.iter(str(record.seq).upper()):
                positions[peptide] += 1
                found.add(peptide)
            for peptide in found:
                records[peptide] += 1
                accessions[peptide].add(record.id)
    if n_records == 0:
        raise ValueError("GENCODE translation reference is empty")
    return {
        p: (records[p], positions[p], tuple(sorted(accessions[p]))) for p in sorted(targets)
    }, n_records
