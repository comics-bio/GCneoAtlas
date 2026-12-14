# Biological logic | SNVs and indels | S3 Peptide generation
# Slide each allowed window across the mutant protein.
# Require overlap with an altered residue or strict crossing of a deletion junction.
# Exclude exact matches anywhere in the full WT protein.
# Missense windows must show one amino acid and one nucleotide difference.

"""Generate altered-region-spanning peptide windows from accepted S2 contexts."""

from __future__ import annotations

from collections import Counter

# =============================================================================
# Parameters
# =============================================================================
ALLOWED_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
# =============================================================================


def legacy_success_rows(
    contexts: list[dict[str, str]],
) -> tuple[list[dict[str, object]], dict[str, dict[str, str]]]:
    """Adapt formal S2 contexts to the small record used by peptide generation."""
    successful: list[dict[str, object]] = []
    lookup: dict[str, dict[str, str]] = {}
    eligible_contexts = [
        row
        for row in contexts
        if row.get("context_selection_status", "primary_protein_event_context")
        == "primary_protein_event_context"
    ]
    for index, context in enumerate(
        sorted(
            eligible_contexts,
            key=lambda row: (
                row["source_id"],
                row["event_id"],
                row["variant_id"],
                row["transcript_id"],
            ),
        ),
        start=1,
    ):
        internal_id = f"FORMAL_CONTEXT_{index:08d}"
        lookup[internal_id] = context
        successful.append(
            {
                "reconstruction_id": internal_id,
                "wt_protein": context["wt_protein_sequence"],
                "mut_protein": context["mut_protein_sequence"],
                "wt_coding_sequence": context["wt_coding_sequence"],
                "mut_coding_sequence": context["mut_coding_sequence"],
                "effect_route": context["effect_route"],
                "common_prefix_aa": int(context["changed_region_start_aa_1based"]) - 1,
                "mut_changed_end_aa": int(context["changed_region_end_aa_1based"]),
            }
        )
    return successful, lookup


def _hamming_distance(left: str, right: str) -> int | None:
    if len(left) != len(right):
        return None
    return sum(a != b for a, b in zip(left, right))


def peptide_rows(
    successful: list[dict[str, object]],
    lengths: tuple[int, ...],
    peptide_class: str,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Generate every valid MUT window overlapping the declared altered AA span."""
    rows: list[dict[str, object]] = []
    excluded: list[dict[str, object]] = []
    seen: set[tuple[object, ...]] = set()
    for record in successful:
        wt = str(record["wt_protein"])
        mut = str(record["mut_protein"])
        wt_coding = str(record["wt_coding_sequence"])
        mut_coding = str(record["mut_coding_sequence"])
        effect_route = str(record["effect_route"])
        changed_start = int(record["common_prefix_aa"])
        changed_end = int(record["mut_changed_end_aa"])
        deletion_junction = (
            effect_route == "inframe_indel" and changed_start == changed_end and len(wt) > len(mut)
        )
        for length in lengths:
            wt_peptide_counts = Counter(
                wt[start : start + length] for start in range(0, max(0, len(wt) - length + 1))
            )
            first = max(0, changed_start - length + 1)
            last = min(changed_end - 1, len(mut) - length)
            for start in range(first, last + 1):
                peptide = mut[start : start + length]
                if len(peptide) != length or not set(peptide).issubset(ALLOWED_AMINO_ACIDS):
                    continue
                changed_overlap = max(
                    0,
                    min(start + length, changed_end) - max(start, changed_start),
                )
                wt_occurrence_count = wt_peptide_counts.get(peptide, 0)
                exclusion_base = {
                    "reconstruction_id": record["reconstruction_id"],
                    "peptide_class": peptide_class,
                    "peptide_length": length,
                    "mutant_peptide": peptide,
                    "peptide_start_aa_1based": start + 1,
                    "peptide_end_aa_1based": start + length,
                }
                spans_deletion_junction = (
                    deletion_junction and start < changed_start < start + length
                )
                if changed_overlap < 1 and not spans_deletion_junction:
                    excluded.append(
                        {
                            **exclusion_base,
                            "exclusion_reason": "does_not_overlap_changed_region",
                        }
                    )
                    continue
                if wt_occurrence_count > 0:
                    excluded.append(
                        {
                            **exclusion_base,
                            "exclusion_reason": (
                                "mutant_peptide_present_in_full_length_WT_protein"
                            ),
                        }
                    )
                    continue

                mutant_nt = mut_coding[start * 3 : (start + length) * 3]
                if effect_route == "missense":
                    wt_peptide = wt[start : start + length]
                    wt_nt = wt_coding[start * 3 : (start + length) * 3]
                    if (
                        _hamming_distance(wt_peptide, peptide) != 1
                        or _hamming_distance(wt_nt, mutant_nt) != 1
                    ):
                        excluded.append(
                            {
                                **exclusion_base,
                                "exclusion_reason": (
                                    "SNV_WT_control_not_single_nt_and_single_aa_difference"
                                ),
                            }
                        )
                        continue

                key = (
                    record["reconstruction_id"],
                    peptide_class,
                    length,
                    start,
                    peptide,
                )
                if key in seen:
                    continue
                seen.add(key)
                rows.append(
                    {
                        "reconstruction_id": record["reconstruction_id"],
                        "peptide_class": peptide_class,
                        "peptide_length": length,
                        "mutant_peptide": peptide,
                        "mutant_peptide_coding_nt": mutant_nt,
                        "peptide_start_aa_1based": start + 1,
                        "peptide_end_aa_1based": start + length,
                        "changed_region_start_aa_1based": changed_start + 1,
                        "changed_region_end_aa_1based": changed_end,
                        "changed_region_overlap_aa_count": changed_overlap,
                        "absent_from_full_length_WT_protein": True,
                        "wt_full_length_occurrence_count": wt_occurrence_count,
                    }
                )
    return rows, excluded
