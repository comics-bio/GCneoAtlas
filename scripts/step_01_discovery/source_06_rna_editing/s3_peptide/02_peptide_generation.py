# Biological logic | RNA editing | S3 Peptide generation
# Generate equal-length WT and edited windows at the same transcript positions.
# Each candidate must cover the changed residue, differ by one nucleotide and one amino acid, and
# agree with translation of the codon-aligned slice.
# Reject windows with stops or ambiguous residues.

"""Generate codon-aligned WT/MUT peptide windows around one edited residue."""

from __future__ import annotations

from typing import Sequence

from Bio.Seq import Seq

# =============================================================================
# Parameters
# =============================================================================
ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_NT = frozenset("ACGT")
# =============================================================================


def translate_nt(sequence: str) -> str:
    """Translate one complete nuclear coding sequence with the standard code."""
    sequence = str(sequence).strip().upper()
    if len(sequence) % 3:
        raise ValueError("Coding sequence length is not divisible by three")
    if set(sequence) - ALLOWED_NT:
        raise ValueError("Coding sequence contains a non-ACGT nucleotide")
    return str(Seq(sequence).translate())


def validate_missense_context(
    wt_protein: str,
    mutant_protein: str,
    wt_cds: str,
    mutant_cds: str,
    changed_index: int,
) -> None:
    """Independently confirm an equal-length, one-NT/one-AA missense context."""
    if len(wt_protein) != len(mutant_protein) or len(wt_cds) != len(mutant_cds):
        raise ValueError("Editing missense WT/MUT contexts must have equal lengths")
    if len(wt_cds) != len(wt_protein) * 3:
        raise ValueError("Editing protein and coding-sequence lengths do not close")
    if translate_nt(wt_cds) != wt_protein or translate_nt(mutant_cds) != mutant_protein:
        raise ValueError("Editing context AA/NT round-trip failed")
    if not 0 <= changed_index < len(mutant_protein):
        raise ValueError("Edited amino-acid index is outside the protein context")

    nt_differences = [
        index
        for index, (wt_base, mutant_base) in enumerate(zip(wt_cds, mutant_cds))
        if wt_base != mutant_base
    ]
    aa_differences = [
        index
        for index, (wt_aa, mutant_aa) in enumerate(zip(wt_protein, mutant_protein))
        if wt_aa != mutant_aa
    ]
    if len(nt_differences) != 1:
        raise ValueError("Editing S3 requires exactly one altered nucleotide")
    if aa_differences != [changed_index]:
        raise ValueError("Editing S3 requires exactly one altered amino acid at the declared site")
    if nt_differences[0] // 3 != changed_index:
        raise ValueError("Editing nucleotide and amino-acid coordinates do not close")


def generate_changed_peptides(
    wt_protein: str,
    mutant_protein: str,
    wt_cds: str,
    mutant_cds: str,
    changed_index: int,
    lengths: Sequence[int] = (8, 9, 10, 11),
) -> list[dict[str, object]]:
    """Generate all valid WT/MUT peptide windows covering the edited residue."""
    rows, _ = generate_changed_peptides_with_audit(
        wt_protein,
        mutant_protein,
        wt_cds,
        mutant_cds,
        changed_index,
        lengths,
    )
    return rows


def generate_changed_peptides_with_audit(
    wt_protein: str,
    mutant_protein: str,
    wt_cds: str,
    mutant_cds: str,
    changed_index: int,
    lengths: Sequence[int] = (8, 9, 10, 11),
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Return valid changed-site windows and every rejected candidate window."""
    wt_protein = str(wt_protein).strip().upper()
    mutant_protein = str(mutant_protein).strip().upper()
    wt_cds = str(wt_cds).strip().upper()
    mutant_cds = str(mutant_cds).strip().upper()
    changed_index = int(changed_index)
    validate_missense_context(
        wt_protein,
        mutant_protein,
        wt_cds,
        mutant_cds,
        changed_index,
    )

    normalized_lengths = tuple(sorted(set(int(value) for value in lengths)))
    if not normalized_lengths or any(length < 1 for length in normalized_lengths):
        raise ValueError("Peptide lengths must be positive")

    rows: list[dict[str, object]] = []
    rejected: list[dict[str, object]] = []
    for length in normalized_lengths:
        start_minimum = max(0, changed_index - length + 1)
        start_maximum = min(changed_index, len(mutant_protein) - length)
        for start in range(start_minimum, start_maximum + 1):
            end = start + length
            wt = wt_protein[start:end]
            mutant = mutant_protein[start:end]
            wt_nt = wt_cds[start * 3 : end * 3]
            mutant_nt = mutant_cds[start * 3 : end * 3]
            if wt == mutant:
                continue
            if set(wt) - ALLOWED_AA or set(mutant) - ALLOWED_AA:
                rejected.append(
                    {
                        "peptide_length": length,
                        "peptide_start_aa_1based": start + 1,
                        "peptide_end_aa_1based": end,
                        "wt_control_peptide": wt,
                        "peptide_sequence": mutant,
                        "qc_reason": "stop_or_ambiguous_amino_acid_in_window",
                    }
                )
                continue
            if not start <= changed_index < end:
                raise AssertionError("Generated peptide does not cover edited residue")
            if translate_nt(wt_nt) != wt or translate_nt(mutant_nt) != mutant:
                raise AssertionError("Generated editing peptide AA/NT mismatch")
            aa_hamming = sum(left != right for left, right in zip(wt, mutant))
            nt_hamming = sum(left != right for left, right in zip(wt_nt, mutant_nt))
            if aa_hamming != 1 or nt_hamming != 1:
                raise ValueError("Editing peptide window is not a one-NT/one-AA change")
            rows.append(
                {
                    "peptide_sequence": mutant,
                    "peptide_coding_nt": mutant_nt,
                    "wt_control_peptide": wt,
                    "wt_control_coding_nt": wt_nt,
                    "wt_control_policy": ("same_transcript_pre_editing_reference_codon"),
                    "wt_mut_aa_hamming_distance": aa_hamming,
                    "wt_mut_nt_hamming_distance": nt_hamming,
                    "peptide_length": length,
                    "peptide_start_aa_1based": start + 1,
                    "peptide_end_aa_1based": end,
                    "contains_target_site": True,
                }
            )
    return rows, rejected
