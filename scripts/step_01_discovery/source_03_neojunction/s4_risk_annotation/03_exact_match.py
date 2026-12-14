# Biological logic | Neojunctions | S4 Reference and risk assessment
# Check the candidate against its own full WT protein, then search exact sequences across all
# GENCODE genes and UniProt.
# Preserve matching positions separately from counts of matched protein records.
# The source gene is a tracing key and does not restrict the GENCODE search.

"""03: Exact-AA screening against paired WT and human protein FASTA files."""

from __future__ import annotations

import gzip
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import ahocorasick
import pandas as pd
from Bio import SeqIO

GENCODE_HIT_COLUMNS = (
    "peptide_sequence",
    "candidate_gene_id",
    "reference_gene_id",
    "reference_transcript_id",
    "reference_protein_id",
    "reference_gene_symbol",
    "match_start_aa_1based",
    "match_end_aa_1based",
    "gene_relationship",
    "reference_id",
)


@dataclass(frozen=True)
class ProteinMatch:
    """Exact peptide hits across distinct FASTA records."""

    match_count: int
    accessions: tuple[str, ...]
    record_ids: tuple[str, ...]


def _normalize_peptides(peptides: set[str]) -> set[str]:
    return {str(peptide).strip().upper() for peptide in peptides if str(peptide).strip()}


def _open_fasta(path: Path):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"required protein FASTA not found: {path}")
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def _accession(record_id: str) -> str:
    fields = str(record_id).split("|")
    return fields[1] if len(fields) >= 3 else str(record_id)


def screen_peptides_against_fasta(
    peptides: set[str],
    fasta_path: Path,
) -> dict[str, ProteinMatch]:
    """Find all exact peptide substrings in one FASTA with Aho-Corasick."""
    patterns = _normalize_peptides(peptides)
    if not patterns:
        return {}
    automaton = ahocorasick.Automaton()
    for peptide in sorted(patterns):
        automaton.add_word(peptide, peptide)
    automaton.make_automaton()
    record_hits: dict[str, set[str]] = {peptide: set() for peptide in patterns}
    accessions: dict[str, set[str]] = {peptide: set() for peptide in patterns}
    with _open_fasta(fasta_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            found = {peptide for _end, peptide in automaton.iter(str(record.seq).upper())}
            for peptide in found:
                record_id = str(record.id)
                record_hits[peptide].add(record_id)
                accessions[peptide].add(_accession(record_id))
    return {
        peptide: ProteinMatch(
            match_count=len(record_hits[peptide]),
            accessions=tuple(sorted(accessions[peptide])),
            record_ids=tuple(sorted(record_hits[peptide])),
        )
        for peptide in sorted(patterns)
        if record_hits[peptide]
    }


def screen_gene_peptides_against_gencode(
    gene_peptide_pairs: set[tuple[str, str]],
    fasta_path: Path,
    hit_rows: list[dict[str, object]] | None = None,
) -> dict[tuple[str, str], ProteinMatch]:
    """Screen all GENCODE genes; retain source-gene keys only for traceability.

    Optional audit rows describe every matched protein position, including
    repeated positions within one protein. Match counts remain record counts.
    """
    normalized_pairs = {
        (str(gene).strip(), str(peptide).strip().upper())
        for gene, peptide in gene_peptide_pairs
        if str(gene).strip() and str(peptide).strip()
    }
    if not normalized_pairs:
        return {}
    candidate_genes_by_peptide: dict[str, set[str]] = defaultdict(set)
    for gene, peptide in normalized_pairs:
        candidate_genes_by_peptide[peptide].add(gene)

    automaton = ahocorasick.Automaton()
    for peptide in sorted(candidate_genes_by_peptide):
        automaton.add_word(peptide, peptide)
    automaton.make_automaton()
    record_hits: dict[tuple[str, str], set[str]] = {pair: set() for pair in normalized_pairs}
    accessions: dict[tuple[str, str], set[str]] = {pair: set() for pair in normalized_pairs}
    with _open_fasta(fasta_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            fields = str(record.id).split("|")
            if len(fields) < 7 or not fields[2]:
                raise ValueError(f"GENCODE translation FASTA header lacks a gene ID: {record.id}")
            gene_id = fields[2]
            for end, peptide in automaton.iter(str(record.seq).upper()):
                for candidate_gene in sorted(candidate_genes_by_peptide[peptide]):
                    key = (candidate_gene, peptide)
                    record_hits[key].add(str(record.id))
                    accessions[key].add(fields[1])
                    if hit_rows is not None:
                        hit_rows.append(
                            {
                                "peptide_sequence": peptide,
                                "candidate_gene_id": candidate_gene,
                                "reference_gene_id": gene_id,
                                "reference_transcript_id": fields[1],
                                "reference_protein_id": fields[0],
                                "reference_gene_symbol": fields[6],
                                "match_start_aa_1based": end - len(peptide) + 2,
                                "match_end_aa_1based": end + 1,
                                "gene_relationship": (
                                    "same_gene" if candidate_gene == gene_id else "cross_gene"
                                ),
                                "reference_id": "gencode_v49_protein_coding_translation",
                            }
                        )
    return {
        key: ProteinMatch(
            match_count=len(record_hits[key]),
            accessions=tuple(sorted(accessions[key])),
            record_ids=tuple(sorted(record_hits[key])),
        )
        for key in sorted(normalized_pairs)
        if record_hits[key]
    }


def attach_wt_exact_match(
    hla_i_occurrences: pd.DataFrame,
    contexts: pd.DataFrame,
) -> pd.DataFrame:
    """Attach reconstruction-specific WT proteins and cached exact-match status."""
    trace = contexts.loc[
        :, ["reconstruction_id", "canonical_gene_id", "reference_sequence"]
    ].rename(
        columns={
            "canonical_gene_id": "wt_pool_gene_id",
            "reference_sequence": "wt_protein",
        }
    )
    detail = hla_i_occurrences.copy()
    detail["peptide_sequence"] = detail["peptide_sequence"].astype(str).str.upper()
    detail = detail.merge(
        trace,
        on="reconstruction_id",
        how="left",
        sort=False,
        validate="many_to_one",
    )
    if detail["wt_protein"].isna().any():
        raise ValueError("S3 HLA-I occurrence lacks a paired S2 WT protein")
    if detail["wt_pool_gene_id"].astype(str).str.strip().eq("").any():
        raise ValueError("S2 WT transcript pool contains a blank canonical gene ID")

    # S3 has many occurrence rows for the same reconstruction-peptide pair.
    # Memoization avoids both repeated substring searches and a second large merge.
    match_cache: dict[tuple[str, str], bool] = {}
    wt_exact_match: list[bool] = []
    for reconstruction_id, peptide, wt_protein in zip(
        detail["reconstruction_id"],
        detail["peptide_sequence"],
        detail["wt_protein"],
        strict=True,
    ):
        key = (str(reconstruction_id), str(peptide))
        match = match_cache.get(key)
        if match is None:
            match = str(peptide) in str(wt_protein)
            match_cache[key] = match
        wt_exact_match.append(match)
    detail["wt_exact_match"] = wt_exact_match
    return detail


def peptides_after_wt_subtraction(detail: pd.DataFrame) -> set[str]:
    """Return the unique UniProt scan universe after paired-WT subtraction."""
    return set(detail.loc[~detail["wt_exact_match"], "peptide_sequence"].astype(str))
