# Biological logic | Annotated splice junctions | S4 Reference and risk assessment
# Search the reference proteomes for exact peptide matches and recover the gene
# associated with each hit.
# Distinguish same-gene, cross-gene and unresolved matches.
# Native same-gene hits still require a test of junction position before they can be accepted.

"""03: Exact-AA screening against paired WT and human protein FASTA files."""

from __future__ import annotations

import gzip
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import ahocorasick
import pandas as pd
from Bio import SeqIO
from gffutils.feature import feature_from_line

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
    """Return cross-gene GENCODE exact matches; audit same-gene matches without excluding them.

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
                    if candidate_gene.split(".")[0] != gene_id.split(".")[0]:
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
                                    "same_gene"
                                    if candidate_gene.split(".")[0] == gene_id.split(".")[0]
                                    else "cross_gene"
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


UNIPROT_HIT_COLUMNS = (
    "peptide_sequence",
    "candidate_gene_id",
    "reference_gene_id",
    "reference_gene_symbol",
    "reference_protein_id",
    "gene_relationship",
    "reference_id",
)


def gencode_symbol_gene_map(fasta_path: Path, gtf_path: Path) -> dict[str, set[str]]:
    """Resolve symbols across all GTF gene types plus registered protein headers.

    UniProt contains translated pseudogene records absent from the GENCODE
    protein-coding FASTA. Full GTF gene identity is therefore required.
    """
    symbols = defaultdict(set)
    opener = gzip.open if Path(gtf_path).suffix == ".gz" else open
    gene_records = 0
    with opener(gtf_path, "rt", encoding="utf-8") as handle:
        for line in handle:
            # Filter the tabular feature type before mature GTF attribute parsing.
            if line.startswith("#") or line.split("\t", 3)[2] != "gene":
                continue
            feature = feature_from_line(line)
            gene_ids = feature.attributes.get("gene_id", [])
            gene_names = feature.attributes.get("gene_name", [])
            if len(gene_ids) != 1 or len(gene_names) != 1:
                raise ValueError("GENCODE gene record lacks one gene_id/gene_name")
            symbols[gene_names[0]].add(gene_ids[0].split(".")[0])
            gene_records += 1
    if not gene_records:
        raise ValueError("Full GENCODE GTF must contain gene records for S4 identity")
    with _open_fasta(fasta_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            fields = record.id.split("|")
            if len(fields) < 7 or not fields[2] or not fields[6]:
                raise ValueError(f"GENCODE header lacks gene identity: {record.id}")
            symbols[fields[6]].add(fields[2].split(".")[0])
    return dict(symbols)


def screen_gene_peptides_against_uniprot(gene_peptide_pairs, fasta_path, symbols, reference_id):
    """Resolve UniProt GN through GENCODE; return cross-gene hits and all-hit audit.

    Unresolved GN hits remain explicitly not evaluable for gene identity. They
    are never reported as an established cross-gene hit or a negative result.
    """
    genes_by_peptide = defaultdict(set)
    for gene, peptide in gene_peptide_pairs:
        genes_by_peptide[str(peptide)].add(str(gene))
    if not genes_by_peptide:
        return {}, pd.DataFrame(columns=UNIPROT_HIT_COLUMNS)
    automaton = ahocorasick.Automaton()
    for peptide in sorted(genes_by_peptide):
        automaton.add_word(peptide, peptide)
    automaton.make_automaton()
    cross_records, rows = defaultdict(set), []
    with _open_fasta(fasta_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            peptides = {peptide for _, peptide in automaton.iter(str(record.seq).upper())}
            if not peptides:
                continue
            gene_symbols = [
                token[3:] for token in record.description.split() if token.startswith("GN=")
            ]
            if len(gene_symbols) > 1:
                raise ValueError(f"Multiple GN fields in UniProt header: {record.id}")
            symbol = gene_symbols[0] if gene_symbols else ""
            reference_genes = symbols.get(symbol, set())
            if len(reference_genes) != 1:
                reference_genes = set()  # Ambiguous GN is not a resolved cross-gene hit.
            for peptide in sorted(peptides):
                for gene in sorted(genes_by_peptide[peptide]):
                    for reference_gene in sorted(reference_genes) or [""]:
                        relation = (
                            "not_evaluable_gene_identity"
                            if not reference_gene
                            else "same_gene"
                            if gene.split(".")[0] == reference_gene
                            else "cross_gene"
                        )
                        if relation == "cross_gene":
                            cross_records[(gene, peptide)].add(record.id)
                        rows.append(
                            dict(
                                peptide_sequence=peptide,
                                candidate_gene_id=gene,
                                reference_gene_id=reference_gene,
                                reference_gene_symbol=symbol,
                                reference_protein_id=record.id,
                                gene_relationship=relation,
                                reference_id=reference_id,
                            )
                        )
    matches = {
        key: ProteinMatch(len(ids), tuple(sorted({_accession(i) for i in ids})), tuple(sorted(ids)))
        for key, ids in cross_records.items()
    }
    return matches, pd.DataFrame(rows, columns=UNIPROT_HIT_COLUMNS)
