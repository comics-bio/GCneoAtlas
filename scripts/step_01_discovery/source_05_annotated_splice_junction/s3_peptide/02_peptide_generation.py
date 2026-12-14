# Biological logic | Annotated splice junctions | S3 Peptide generation
# Generate peptide windows from the native coding segment and record exactly where
# they intersect the physical junction.
# Keep amino acid and nucleotide coordinates aligned.
# The annotated branch requires junction overlap even when the sequence has no novel residue
# relative to the reference.

"""02: Explicit novel-region and physical-junction peptide generation."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

from Bio.Seq import Seq

# ======================== PARAMETERS ========================
HLA_I_LENGTHS = (8, 9, 10, 11)
HLA_II_LENGTHS = tuple(range(13, 26))
VALID_CODING_DNA = frozenset("ACGT")
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
# ============================================================


@dataclass(frozen=True)
class NovelRegion:
    """Represent a 0-based half-open novel AA region or deletion junction."""

    start0: int
    end0: int
    overlap_class: str


@dataclass(frozen=True)
class PeptideCandidate:
    """Represent one peptide with auditable AA and coding-NT coordinates."""

    peptide: str
    length: int
    aa_start_1based: int
    aa_end_1based: int
    nt_start0: int
    nt_end0: int
    peptide_nt: str
    novel_overlap_class: str
    contains_physical_junction: bool = False
    junction_overlap_class: str = ""


def translate_coding_nt(coding_nt: str) -> str:
    """Translate an unambiguous, stop-free coding sequence exactly."""
    normalized = str(coding_nt).upper()
    if len(normalized) % 3:
        raise ValueError("coding nucleotide sequence length must be divisible by 3")
    if set(normalized).difference(VALID_CODING_DNA):
        raise ValueError("coding nucleotide sequence must contain only A/C/G/T")
    translated = str(Seq(normalized).translate())
    if set(translated).difference(STANDARD_AMINO_ACIDS):
        raise ValueError(
            "coding nucleotide sequence must translate to standard amino acids without stop"
        )
    return translated


def derive_novel_region(
    wt_protein: str,
    mut_protein: str,
    frame_preserved: bool,
) -> NovelRegion:
    """Locate a mutant AA interval or an in-frame deletion junction."""
    wt = str(wt_protein)
    mut = str(mut_protein)
    prefix = 0
    while prefix < min(len(wt), len(mut)) and wt[prefix] == mut[prefix]:
        prefix += 1
    if not frame_preserved:
        return NovelRegion(prefix, len(mut), "frameshift_neoorf")

    suffix = 0
    maximum_suffix = min(len(wt) - prefix, len(mut) - prefix)
    while suffix < maximum_suffix and wt[-suffix - 1] == mut[-suffix - 1]:
        suffix += 1
    mutant_end0 = len(mut) - suffix
    if mutant_end0 == prefix:
        return NovelRegion(prefix, prefix, "in_frame_novel_junction")
    return NovelRegion(prefix, mutant_end0, "in_frame_novel_aa")


def _overlap_class(
    peptide_start0: int,
    peptide_end0: int,
    novel_region: NovelRegion,
) -> str | None:
    if novel_region.overlap_class == "in_frame_novel_junction":
        if peptide_start0 < novel_region.start0 < peptide_end0:
            return "crosses_in_frame_junction"
        return None
    if peptide_start0 < novel_region.end0 and peptide_end0 > novel_region.start0:
        if novel_region.overlap_class == "frameshift_neoorf":
            return "contains_frameshift_derived_aa"
        return "contains_in_frame_novel_aa"
    return None


def validate_peptide_novel_overlap(
    aa_start_1based: int,
    aa_end_1based: int,
    novel_region: NovelRegion,
) -> bool:
    """Recompute novel-region overlap from public 1-based AA coordinates."""
    start1 = int(aa_start_1based)
    end1 = int(aa_end_1based)
    if start1 < 1 or end1 < start1:
        return False
    return _overlap_class(start1 - 1, end1, novel_region) is not None


def _bounded_starts(first: int, last: int, maximum: int) -> range:
    lower = max(0, first)
    upper = min(maximum, last)
    return range(lower, upper + 1) if lower <= upper else range(0)


def _eligible_window_starts(
    protein_length: int,
    peptide_length: int,
    novel_region: NovelRegion,
    junction_coding_offset0: int | None,
) -> list[int]:
    """Return only windows that can overlap novel AA or the physical boundary."""
    maximum = protein_length - peptide_length
    if maximum < 0:
        return []
    starts: set[int] = set()
    starts.update(
        _bounded_starts(
            novel_region.start0 - peptide_length + 1,
            novel_region.end0 - 1,
            maximum,
        )
    )
    if junction_coding_offset0 is not None:
        junction = int(junction_coding_offset0)
        starts.update(
            _bounded_starts(
                junction // 3 - peptide_length + 1,
                (junction - 1) // 3,
                maximum,
            )
        )
    return sorted(starts)


def _generate_candidates(
    protein: str,
    coding_nt: str,
    peptide_lengths: tuple[int, ...],
    novel_region: NovelRegion,
    junction_coding_offset0: int | None,
) -> list[PeptideCandidate]:
    lengths = tuple(sorted({int(length) for length in peptide_lengths}))
    if not lengths or any(length <= 0 for length in lengths):
        raise ValueError("peptide lengths must be positive")
    if not 0 <= novel_region.start0 <= novel_region.end0 <= len(protein):
        raise ValueError("novel AA region is outside the mutant protein")

    candidates: list[PeptideCandidate] = []
    for length in lengths:
        for peptide_start0 in _eligible_window_starts(
            len(protein), length, novel_region, junction_coding_offset0
        ):
            peptide_end0 = peptide_start0 + length
            nt_start0 = peptide_start0 * 3
            nt_end0 = peptide_end0 * 3
            novel_overlap = _overlap_class(peptide_start0, peptide_end0, novel_region)
            spans_physical_junction = bool(
                junction_coding_offset0 is not None
                and nt_start0 < int(junction_coding_offset0) < nt_end0
            )
            if novel_overlap is None and not spans_physical_junction:
                continue
            if spans_physical_junction:
                junction_class = (
                    "between_codon_junction"
                    if int(junction_coding_offset0) % 3 == 0
                    else "within_codon_junction"
                )
            elif novel_region.overlap_class == "frameshift_neoorf":
                junction_class = "frameshift_neoorf_distal"
            elif novel_region.overlap_class == "in_frame_novel_aa":
                junction_class = "in_frame_novel_aa_distal"
            else:
                junction_class = "in_frame_inferred_junction_distal"
            candidates.append(
                PeptideCandidate(
                    peptide=protein[peptide_start0:peptide_end0],
                    length=length,
                    aa_start_1based=peptide_start0 + 1,
                    aa_end_1based=peptide_end0,
                    nt_start0=nt_start0,
                    nt_end0=nt_end0,
                    peptide_nt=coding_nt[nt_start0:nt_end0],
                    novel_overlap_class=novel_overlap or "physical_junction_only",
                    contains_physical_junction=spans_physical_junction,
                    junction_overlap_class=junction_class,
                )
            )
    return candidates


def generate_peptide_classes(
    protein: str,
    coding_nt: str,
    novel_region: NovelRegion,
    junction_coding_offset0: int | None,
    class_lengths: Mapping[str, tuple[int, ...]],
) -> dict[str, list[PeptideCandidate]]:
    """Validate one context once, then generate each requested MHC interface."""
    sequence = str(protein)
    nucleotides = str(coding_nt).upper()
    if translate_coding_nt(nucleotides) != sequence:
        raise ValueError("coding nucleotide sequence does not retranslate to protein")
    return {
        mhc_class: _generate_candidates(
            sequence,
            nucleotides,
            lengths,
            novel_region,
            junction_coding_offset0,
        )
        for mhc_class, lengths in class_lengths.items()
    }


def generate_novel_region_peptides(
    protein: str,
    coding_nt: str,
    peptide_lengths: tuple[int, ...],
    novel_region: NovelRegion,
) -> list[PeptideCandidate]:
    """Generate all peptide windows overlapping the audited novel AA region."""
    return generate_peptide_classes(
        protein,
        coding_nt,
        novel_region,
        None,
        {"novel": peptide_lengths},
    )["novel"]


def generate_junction_aware_peptides(
    protein: str,
    coding_nt: str,
    peptide_lengths: tuple[int, ...],
    novel_region: NovelRegion,
    junction_coding_offset0: int | None,
) -> list[PeptideCandidate]:
    """Generate the union of novel-region and exact physical-junction windows."""
    return generate_peptide_classes(
        protein,
        coding_nt,
        novel_region,
        junction_coding_offset0,
        {"junction": peptide_lengths},
    )["junction"]
