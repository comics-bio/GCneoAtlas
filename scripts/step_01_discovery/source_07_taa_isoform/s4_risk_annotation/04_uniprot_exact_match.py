# Biological logic | Tumor-associated isoforms | S4 Reference and risk assessment
# Search canonical and additional UniProt proteins for exact peptide sequences and report
# matching accessions by gene relationship.
# Preserve missing gene annotations under the documented conservative classification.
# These UniProt hits supply supplementary evidence alongside the GENCODE-based
# specificity decision.

"""Annotate exact TAA peptide matches in the declared human UniProt FASTAs."""

from __future__ import annotations

import gzip
import re
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

from Bio import SeqIO

LEGAL_AA = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass
class Node:
    next: dict[str, int] = field(default_factory=dict)
    failure: int = 0
    outputs: list[str] = field(default_factory=list)


def _fasta_records(path: Path) -> Iterator[tuple[str, str]]:
    source = Path(path)
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"Missing UniProt human proteome FASTA: {source}")
    if str(source).endswith(".gz"):
        handle = gzip.open(source, "rt", encoding="utf-8", errors="replace")
    else:
        handle = source.open("r", encoding="utf-8", errors="replace")
    with handle:
        for record in SeqIO.parse(handle, "fasta"):
            yield record.description, str(record.seq).upper()


def _gene(header: str) -> str:
    match = re.search(r"(?:^|\s)GN=([^\s]+)", header)
    return match.group(1).upper() if match else "not_available"


def _accession(header: str) -> str:
    parts = header.split("|", 2)
    return parts[1] if len(parts) > 1 else header.split()[0]


def build_automaton(patterns: Iterable[str]) -> list[Node]:
    unique_patterns = sorted(set(patterns))
    if not unique_patterns:
        raise ValueError("Cannot build a UniProt matcher without TAA peptides")
    if any(not pattern or set(pattern) - LEGAL_AA for pattern in unique_patterns):
        raise ValueError("UniProt exact-match query contains an illegal peptide")
    nodes = [Node()]
    for pattern in unique_patterns:
        current = 0
        for residue in pattern:
            current = nodes[current].next.setdefault(residue, len(nodes))
            if current == len(nodes):
                nodes.append(Node())
        nodes[current].outputs.append(pattern)
    queue: deque[int] = deque(nodes[0].next.values())
    while queue:
        current = queue.popleft()
        for residue, child in nodes[current].next.items():
            queue.append(child)
            fallback = nodes[current].failure
            while fallback and residue not in nodes[fallback].next:
                fallback = nodes[fallback].failure
            nodes[child].failure = nodes[fallback].next.get(residue, 0)
            nodes[child].outputs.extend(nodes[nodes[child].failure].outputs)
    return nodes


def exact_proteome_matches(
    peptide_to_source_genes: dict[str, set[str]], fasta_paths: Iterable[Path]
) -> dict[str, dict[str, object]]:
    """Return exact same/other-gene matches without applying a candidate filter."""
    if not peptide_to_source_genes:
        return {}
    nodes = build_automaton(peptide_to_source_genes)
    matches: dict[str, set[tuple[str, str]]] = {
        peptide: set() for peptide in peptide_to_source_genes
    }
    n_records = 0
    for path in fasta_paths:
        for header, sequence in _fasta_records(Path(path)):
            n_records += 1
            gene = _gene(header)
            accession = _accession(header)
            state = 0
            for residue in sequence:
                while state and residue not in nodes[state].next:
                    state = nodes[state].failure
                state = nodes[state].next.get(residue, 0)
                for peptide in nodes[state].outputs:
                    matches[peptide].add((accession, gene))
    if n_records == 0:
        raise ValueError("Declared UniProt FASTAs contain no protein records")

    output: dict[str, dict[str, object]] = {}
    for peptide, records in matches.items():
        source_genes = {gene.upper() for gene in peptide_to_source_genes[peptide]}
        same = sorted(accession for accession, gene in records if gene in source_genes)
        other = sorted(accession for accession, gene in records if gene not in source_genes)
        missing_gene = sorted(accession for accession, gene in records if gene == "not_available")
        output[peptide] = {
            "same_gene_exact_match_accessions": ";".join(same),
            "other_gene_exact_match_accessions": ";".join(other),
            "other_gene_exact_match_risk": bool(other),
            # Compatibility with the accepted S4 table: records lacking GN= have
            # historically been treated conservatively as other-gene matches.
            "uniprot_risk_unknown": False,
            "missing_gene_annotation_accessions": ";".join(missing_gene),
        }
    return output
