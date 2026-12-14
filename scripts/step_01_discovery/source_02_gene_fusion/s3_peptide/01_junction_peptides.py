# Biological logic | Gene fusions | S3 Peptide generation
# For an intercodon join, require residues on both sides of the amino acid boundary.
# For an intracodon join, require the window to contain the junction codon.
# Exactly one of these two zero-based junction representations must be defined for each context.

"""Generate amino-acid windows that span one exact Fusion junction."""

from __future__ import annotations


def generate_junction_peptides(
    protein: str,
    junction_boundary_aa0: int | None,
    junction_codon_aa0: int | None,
    lengths: tuple[int, ...],
) -> list[dict[str, object]]:
    """Generate every window that crosses or contains the exact junction."""
    if (junction_boundary_aa0 is None) == (junction_codon_aa0 is None):
        raise ValueError("exactly one junction representation is required")
    rows: list[dict[str, object]] = []
    for length in lengths:
        if length <= 0 or length > len(protein):
            continue
        for start in range(0, len(protein) - length + 1):
            end = start + length
            between = junction_boundary_aa0 is not None and start < junction_boundary_aa0 < end
            within = junction_codon_aa0 is not None and start <= junction_codon_aa0 < end
            if between or within:
                rows.append(
                    {
                        "peptide": protein[start:end],
                        "start_aa0": start,
                        "end_aa0": end,
                        "junction_overlap_class": ("between_codon" if between else "within_codon"),
                    }
                )
    return rows
