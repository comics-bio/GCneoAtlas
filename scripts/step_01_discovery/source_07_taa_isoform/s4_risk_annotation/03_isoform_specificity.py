# Biological logic | Tumor-associated isoforms | S4 Reference and risk assessment
# Find all GENCODE translations carrying the exact peptide.
# Within the parent gene, every carrier must belong to the admitted candidate ENST set.
# Record any other-gene carrier separately, even if that gene also has an admitted isoform.

"""Exact GENCODE peptide carriers and candidate-transcript-set specificity."""

from collections import defaultdict
from pathlib import Path

import ahocorasick
from Bio import SeqIO

LEGAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def candidate_transcript_sets(membership_rows):
    """Fix each gene's allowed transcript set at source admission, before S4."""
    candidates = defaultdict(set)
    for row in membership_rows:
        if row["frequency_gate_status"] == "included":
            candidates[row["gene_id"]].add(row["transcript_id"])
    if not candidates:
        raise ValueError("No source-admitted TAA candidate transcript sets")
    return dict(candidates)


def reference_translation_carriers(peptides, fasta_path, context_rows):
    """Scan all translations, including NMD, partial CDS and other genes.

    Count a transcript once per peptide, regardless of repeated positions.
    Keep exact versioned identities from the official GENCODE FASTA header.
    """
    queries = sorted(set(peptides))
    if not queries or any(not peptide or set(peptide) - LEGAL_AA for peptide in queries):
        raise ValueError("GENCODE query peptides are empty or contain invalid amino acids")
    automaton = ahocorasick.Automaton()
    for peptide in queries:
        automaton.add_word(peptide, peptide)
    automaton.make_automaton()
    expected = {}
    for row in context_rows:
        value = (row["gene_id"], row["protein_id"], row["isoform_protein_sequence"])
        if expected.setdefault(row["transcript_id"], value) != value:
            raise ValueError("Conflicting native protein contexts for one transcript")
    carriers = {peptide: set() for peptide in queries}
    references = {}
    checked = set()
    with Path(fasta_path).open(encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            fields = record.id.split("|")
            if (
                len(fields) < 8
                or not fields[1].startswith("ENST")
                or not fields[2].startswith("ENSG")
            ):
                raise ValueError(f"Unexpected GENCODE translation header: {record.id}")
            protein_id, transcript_id, gene_id = fields[:3]
            if transcript_id in references:
                raise ValueError(f"Duplicate reference transcript: {transcript_id}")
            sequence = str(record.seq)
            if not sequence:
                raise ValueError(f"Empty reference translation: {transcript_id}")
            references[transcript_id] = {
                "transcript_id": transcript_id,
                "protein_id": protein_id,
                "gene_id": gene_id,
                "transcript_symbol": fields[5],
                "gene_symbol": fields[6],
                "protein_length": len(sequence),
                "protein_has_X": "X" in sequence,
            }
            if transcript_id in expected:
                if expected[transcript_id] != (gene_id, protein_id, sequence):
                    raise ValueError(
                        f"Native context differs from reference translation: {transcript_id}"
                    )
                checked.add(transcript_id)
            for peptide in {peptide for _, peptide in automaton.iter(sequence)}:
                carriers[peptide].add(transcript_id)
    if checked != set(expected):
        raise ValueError(
            f"Native contexts missing from reference FASTA: {sorted(set(expected) - checked)}"
        )
    if not references or any(not matches for matches in carriers.values()):
        raise ValueError("Reference FASTA is empty or a source peptide has no reference carrier")
    return carriers, references


def isoform_specificity(occurrence, candidate_transcript_ids, carriers, references):
    """Allow sharing within C_g; exclude carriers outside C_g or in another gene."""
    peptide = occurrence["peptide_sequence"]
    gene_id = occurrence["gene_id"]
    source_transcript = occurrence["transcript_id"]
    candidates = set(candidate_transcript_ids)
    matches = carriers[peptide]
    if source_transcript not in candidates or source_transcript not in matches:
        raise ValueError("Peptide source is absent from its admitted/reference carrier set")
    if any(
        transcript not in references or references[transcript]["gene_id"] != gene_id
        for transcript in candidates
    ):
        raise ValueError("Candidate transcript set is missing from FASTA or crosses genes")
    same_gene = {
        transcript for transcript in matches if references[transcript]["gene_id"] == gene_id
    }
    non_candidate = same_gene - candidates
    other_genes = {references[transcript]["gene_id"] for transcript in matches - same_gene}
    same_gene_reason = (
        "shared_with_same_gene_non_candidate_isoform"
        if non_candidate
        else "single_candidate_isoform_specific"
        if len(same_gene) == 1
        else "candidate_isoform_group_specific"
    )
    return {
        "isoform_specificity_status": "excluded" if non_candidate else "included",
        "isoform_specificity_reason": same_gene_reason,
        "matched_comparator_transcript_ids": ";".join(sorted(non_candidate)),
        "candidate_carrier_transcript_ids": ";".join(sorted(same_gene & candidates)),
        "other_gene_exact_match_risk": bool(other_genes),
        "matched_other_gene_ids": ";".join(sorted(other_genes)),
    }
