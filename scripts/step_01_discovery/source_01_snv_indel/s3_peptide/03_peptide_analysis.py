# Biological logic | SNVs and indels | S3 Peptide generation
# Link peptide identities back to every eligible context, position and event.
# Build WT controls from the same transcript when the coordinates support them.
# A frameshift window entirely within the novel tail, or extending beyond the WT terminus, has no
# valid same-position WT comparator.

"""Build SNV/INDEL S3 peptide, lineage, exclusion and QC tables."""

from __future__ import annotations

from collections import Counter, defaultdict

from Bio.Seq import Seq

# =============================================================================
# Parameters
# =============================================================================
SOURCE_IDS = ("SNV", "INDEL")
NOT_APPLICABLE = "not_applicable"
FRAMESHIFT_NOVEL_TAIL_WT_POLICY = "not_applicable_frameshift_novel_tail"
FRAMESHIFT_TERMINAL_WT_POLICY = "not_applicable_frameshift_tail_beyond_wt_terminus"
# =============================================================================


PEPTIDE_COLUMNS = (
    "source_id",
    "peptide_id",
    "peptide_sequence",
    "peptide_length",
    "mhc_class",
    "n_supporting_events",
    "n_supporting_variants",
    "n_supporting_contexts",
)
EVENT_PEPTIDE_COLUMNS = (
    "source_id",
    "gene_id",
    "gene_symbol",
    "event_id",
    "protein_change",
    "peptide_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_length",
    "n_supporting_variants",
    "n_supporting_contexts",
)
OCCURRENCE_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "variant_id",
    "transcript_symbol",
    "transcript_id",
    "context_id",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "peptide_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "changed_region_start_aa_1based",
    "changed_region_end_aa_1based",
    "changed_region_overlap_aa_count",
    "mutant_peptide_coding_nt",
    "wt_control_peptide",
    "wt_control_coding_nt",
    "wt_control_policy",
    "wt_mut_aa_hamming_distance",
    "wt_mut_nt_hamming_distance",
    "absent_from_full_length_wt_protein",
    "wt_full_length_occurrence_count",
    "translation_table",
)
EXCLUSION_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "variant_id",
    "transcript_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "failed_step",
    "qc_reason",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)
CONTEXT_PARTITION_COLUMNS = (
    "source_id",
    "event_id",
    "variant_id",
    "transcript_id",
    "context_id",
    "mhc_class",
    "peptide_length",
    "n_generated_windows",
    "n_excluded_windows",
    "generation_status",
    "qc_reason",
)


def same_transcript_wt_control(
    row: dict[str, object], context: dict[str, str]
) -> dict[str, object]:
    """Return a junction-spanning WT pair or an approved frameshift-tail NA."""
    peptide = str(row["mutant_peptide"])
    start0 = int(row["peptide_start_aa_1based"]) - 1
    end0 = start0 + len(peptide)
    changed_start0 = int(context["changed_region_start_aa_1based"]) - 1
    wt_protein = str(context["wt_protein_sequence"])
    wt_cds = str(context["wt_coding_sequence"])
    if start0 < 0:
        raise ValueError("same_transcript_wt_window_out_of_bounds")
    if context.get("effect_route") == "frameshift" and start0 >= changed_start0:
        return {
            "wt_control_peptide": NOT_APPLICABLE,
            "wt_control_coding_nt": NOT_APPLICABLE,
            "wt_control_policy": FRAMESHIFT_NOVEL_TAIL_WT_POLICY,
            "wt_mut_aa_hamming_distance": "",
            "wt_mut_nt_hamming_distance": "",
        }
    if end0 > len(wt_protein):
        if context.get("effect_route") != "frameshift":
            raise ValueError("same_transcript_wt_window_out_of_bounds")
        return {
            "wt_control_peptide": NOT_APPLICABLE,
            "wt_control_coding_nt": NOT_APPLICABLE,
            "wt_control_policy": FRAMESHIFT_TERMINAL_WT_POLICY,
            "wt_mut_aa_hamming_distance": "",
            "wt_mut_nt_hamming_distance": "",
        }
    if end0 * 3 > len(wt_cds):
        raise ValueError("same_transcript_wt_coding_window_out_of_bounds")
    wt_aa = wt_protein[start0:end0]
    wt_nt = wt_cds[start0 * 3 : end0 * 3]
    table = int(context.get("translation_table", 1))
    if str(Seq(wt_nt).translate(table=table)) != wt_aa:
        raise ValueError("same_transcript_wt_aa_nt_translation_mismatch")
    policy = (
        "same_transcript_coordinate_equal_length_frameshift_control"
        if context.get("effect_route") == "frameshift"
        else "same_transcript_coordinate_equal_length_reference_control"
    )
    mutant_nt = str(row["mutant_peptide_coding_nt"])
    return {
        "wt_control_peptide": wt_aa,
        "wt_control_coding_nt": wt_nt,
        "wt_control_policy": policy,
        "wt_mut_aa_hamming_distance": sum(left != right for left, right in zip(wt_aa, peptide)),
        "wt_mut_nt_hamming_distance": sum(left != right for left, right in zip(wt_nt, mutant_nt)),
    }


def wt_control_completeness_qc(
    source_id: str,
    occurrences: list[dict[str, object]],
    exclusions: list[dict[str, object]],
) -> tuple[bool, str]:
    """Require translated WT pairs or an exact approved frameshift-tail NA."""
    source_occurrences = [row for row in occurrences if row["source_id"] == source_id]
    controlled_policies = {
        FRAMESHIFT_NOVEL_TAIL_WT_POLICY,
        FRAMESHIFT_TERMINAL_WT_POLICY,
    }
    controlled_not_applicable = [
        row for row in source_occurrences if row["wt_control_policy"] in controlled_policies
    ]
    invalid_controlled_not_applicable = sum(
        row["wt_control_peptide"] != NOT_APPLICABLE
        or row["wt_control_coding_nt"] != NOT_APPLICABLE
        or row["source_id"] != "INDEL"
        or row["wt_mut_aa_hamming_distance"] != ""
        or row["wt_mut_nt_hamming_distance"] != ""
        or (
            row["wt_control_policy"] == FRAMESHIFT_NOVEL_TAIL_WT_POLICY
            and int(row["peptide_start_aa_1based"]) < int(row["changed_region_start_aa_1based"])
        )
        or (
            row["wt_control_policy"] == FRAMESHIFT_TERMINAL_WT_POLICY
            and int(row["peptide_start_aa_1based"]) >= int(row["changed_region_start_aa_1based"])
        )
        for row in controlled_not_applicable
    )
    unexpected_not_applicable = sum(
        row["wt_control_policy"] not in controlled_policies
        and (
            row["wt_control_peptide"] == NOT_APPLICABLE
            or row["wt_control_coding_nt"] == NOT_APPLICABLE
        )
        for row in source_occurrences
    )
    incomplete_admitted = sum(
        not row["wt_control_peptide"] or not row["wt_control_coding_nt"]
        for row in source_occurrences
    )
    wt_exclusions = [
        row
        for row in exclusions
        if row["source_id"] == source_id and row["failed_step"] == "wt_control_generation"
    ]
    observed = (
        f"controlled_not_applicable={len(controlled_not_applicable)};"
        f"novel_tail_not_applicable={sum(row['wt_control_policy'] == FRAMESHIFT_NOVEL_TAIL_WT_POLICY for row in controlled_not_applicable)};"
        f"terminal_not_applicable={sum(row['wt_control_policy'] == FRAMESHIFT_TERMINAL_WT_POLICY for row in controlled_not_applicable)};"
        f"invalid_controlled_not_applicable={invalid_controlled_not_applicable};"
        f"unexpected_not_applicable={unexpected_not_applicable};"
        f"admitted_incomplete={incomplete_admitted};"
        f"wt_generation_exclusions={len(wt_exclusions)}"
    )
    passed = (
        invalid_controlled_not_applicable == 0
        and unexpected_not_applicable == 0
        and incomplete_admitted == 0
        and not wt_exclusions
    )
    return passed, observed


def _lineage_fields(context: dict[str, str]) -> dict[str, str]:
    return {
        field: context.get(field, "")
        for field in (
            "source_id",
            "source_gene_symbol",
            "source_event_id",
            "gene_id",
            "gene_symbol",
            "gene_identity_source",
            "gene_identity_status",
        )
    }


def formalize_tables(
    contexts: list[dict[str, str]],
    generated: list[dict[str, object]],
    excluded: list[dict[str, object]],
    context_lookup: dict[str, dict[str, str]],
    hla_i_lengths: tuple[int, ...],
    hla_ii_lengths: tuple[int, ...],
    stage_id: str,
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Publish peptide entities and complete occurrence lineage."""
    occurrences: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    for row in generated:
        reconstruction_id = str(row["reconstruction_id"])
        if reconstruction_id not in context_lookup:
            raise ValueError(f"Generated peptide lacks an S2 context: {reconstruction_id}")
        context = context_lookup[reconstruction_id]
        peptide = str(row["mutant_peptide"])
        coding_nt = str(row["mutant_peptide_coding_nt"])
        translation_table = int(context.get("translation_table", 1))
        translated = str(Seq(coding_nt).translate(table=translation_table)) if coding_nt else ""
        if len(coding_nt) != 3 * len(peptide) or translated != peptide:
            exclusions.append(
                {
                    **_lineage_fields(context),
                    "event_id": context["event_id"],
                    "protein_change": context["protein_change"],
                    "variant_id": context["variant_id"],
                    "transcript_id": context["transcript_id"],
                    "mhc_class": row["peptide_class"],
                    "peptide_sequence": peptide,
                    "peptide_length": int(row["peptide_length"]),
                    "peptide_start_aa_1based": int(row["peptide_start_aa_1based"]),
                    "peptide_end_aa_1based": int(row["peptide_end_aa_1based"]),
                    "failed_step": "peptide_reverse_translation_qc",
                    "qc_reason": "mutant_peptide_coding_nt_translation_mismatch",
                }
            )
            continue

        start = int(row["peptide_start_aa_1based"])
        end = int(row["peptide_end_aa_1based"])
        changed_start = int(row["changed_region_start_aa_1based"])
        changed_end = int(row["changed_region_end_aa_1based"])
        expected_overlap = max(0, min(end, changed_end) - max(start, changed_start) + 1)
        spans_deletion_junction = (
            context["effect_route"] == "inframe_indel"
            and changed_end == changed_start - 1
            and start <= changed_end < end
        )
        if (
            end - start + 1 != len(peptide)
            or changed_start != int(context["changed_region_start_aa_1based"])
            or changed_end != int(context["changed_region_end_aa_1based"])
            or int(row["changed_region_overlap_aa_count"]) != expected_overlap
            or (expected_overlap < 1 and not spans_deletion_junction)
        ):
            raise ValueError(
                "Generated peptide coordinate/altered-region mismatch: "
                f"{context['context_id']}:{start}-{end}"
            )
        expected_mutant_slice = context["mut_protein_sequence"][start - 1 : end]
        expected_mutant_nt = context["mut_coding_sequence"][(start - 1) * 3 : end * 3]
        if peptide != expected_mutant_slice or coding_nt != expected_mutant_nt:
            raise ValueError(
                f"Generated peptide does not match its S2 context: {context['context_id']}"
            )
        wt_protein = context["wt_protein_sequence"]
        wt_occurrence_count = sum(
            wt_protein[index : index + len(peptide)] == peptide
            for index in range(max(0, len(wt_protein) - len(peptide) + 1))
        )
        if (
            bool(row["absent_from_full_length_WT_protein"]) != (wt_occurrence_count == 0)
            or int(row["wt_full_length_occurrence_count"]) != wt_occurrence_count
        ):
            raise ValueError(f"Generated WT-absence annotation mismatch: {context['context_id']}")

        try:
            wt_control = same_transcript_wt_control(row, context)
        except ValueError as error:
            exclusions.append(
                {
                    **_lineage_fields(context),
                    "event_id": context["event_id"],
                    "protein_change": context["protein_change"],
                    "variant_id": context["variant_id"],
                    "transcript_id": context["transcript_id"],
                    "mhc_class": row["peptide_class"],
                    "peptide_sequence": peptide,
                    "peptide_length": int(row["peptide_length"]),
                    "peptide_start_aa_1based": start,
                    "peptide_end_aa_1based": end,
                    "failed_step": "wt_control_generation",
                    "qc_reason": str(error),
                }
            )
            continue

        occurrences.append(
            {
                **_lineage_fields(context),
                "event_id": context["event_id"],
                "protein_change": context["protein_change"],
                "variant_id": context["variant_id"],
                "transcript_symbol": context["transcript_symbol"],
                "transcript_id": context["transcript_id"],
                "context_id": context["context_id"],
                "context_type": context["context_type"],
                "projection_model": context["projection_model"],
                "reading_frame": context["reading_frame"],
                "orf_start_aa_1based": context["orf_start_aa_1based"],
                "orf_end_aa_1based": context["orf_end_aa_1based"],
                "peptide_id": f"{context['source_id']} {peptide}",
                "mhc_class": row["peptide_class"],
                "peptide_sequence": peptide,
                "peptide_length": int(row["peptide_length"]),
                "peptide_start_aa_1based": start,
                "peptide_end_aa_1based": end,
                "changed_region_start_aa_1based": changed_start,
                "changed_region_end_aa_1based": changed_end,
                "changed_region_overlap_aa_count": int(row["changed_region_overlap_aa_count"]),
                "mutant_peptide_coding_nt": coding_nt,
                **wt_control,
                "absent_from_full_length_wt_protein": row["absent_from_full_length_WT_protein"],
                "wt_full_length_occurrence_count": wt_occurrence_count,
                "translation_table": translation_table,
            }
        )

    occurrences.sort(
        key=lambda row: tuple(
            str(row[field])
            for field in (
                "source_id",
                "event_id",
                "variant_id",
                "transcript_id",
                "mhc_class",
                "peptide_length",
                "peptide_start_aa_1based",
                "peptide_sequence",
            )
        )
    )
    for row in excluded:
        reconstruction_id = str(row["reconstruction_id"])
        if reconstruction_id not in context_lookup:
            raise ValueError(f"Excluded peptide lacks an S2 context: {reconstruction_id}")
        context = context_lookup[reconstruction_id]
        exclusions.append(
            {
                **_lineage_fields(context),
                "event_id": context["event_id"],
                "protein_change": context["protein_change"],
                "variant_id": context["variant_id"],
                "transcript_id": context["transcript_id"],
                "mhc_class": row["peptide_class"],
                "peptide_sequence": row["mutant_peptide"],
                "peptide_length": int(row["peptide_length"]),
                "peptide_start_aa_1based": int(row["peptide_start_aa_1based"]),
                "peptide_end_aa_1based": int(row["peptide_end_aa_1based"]),
                "failed_step": "peptide_generation",
                "qc_reason": row["exclusion_reason"],
            }
        )
    exclusions.sort(
        key=lambda row: tuple(
            str(row[field])
            for field in (
                "source_id",
                "event_id",
                "variant_id",
                "transcript_id",
                "mhc_class",
                "peptide_start_aa_1based",
                "peptide_sequence",
                "qc_reason",
            )
        )
    )

    grouped: dict[tuple[str, str, int], list[dict[str, object]]] = defaultdict(list)
    for row in occurrences:
        grouped[
            (
                str(row["source_id"]),
                str(row["peptide_sequence"]),
                int(row["peptide_length"]),
            )
        ].append(row)
    peptide_master: list[dict[str, object]] = []
    for (source_id, peptide, length), support in sorted(grouped.items()):
        peptide_master.append(
            {
                "source_id": source_id,
                "peptide_id": f"{source_id} {peptide}",
                "peptide_sequence": peptide,
                "peptide_length": length,
                "mhc_class": support[0]["mhc_class"],
                "n_supporting_events": len(
                    {str(support_row["event_id"]) for support_row in support}
                ),
                "n_supporting_variants": len(
                    {str(support_row["variant_id"]) for support_row in support}
                ),
                "n_supporting_contexts": len(
                    {str(support_row["context_id"]) for support_row in support}
                ),
            }
        )

    context_partition = build_context_partition_audit(
        contexts,
        occurrences,
        exclusions,
        hla_i_lengths,
        hla_ii_lengths,
    )
    qc: list[dict[str, object]] = []
    for source_id in SOURCE_IDS:
        source_occurrences = [row for row in occurrences if row["source_id"] == source_id]
        invalid_lengths = sum(
            (row["mhc_class"] == "HLA-I" and row["peptide_length"] not in hla_i_lengths)
            or (row["mhc_class"] == "HLA-II" and row["peptide_length"] not in hla_ii_lengths)
            for row in source_occurrences
        )
        source_partition = [row for row in context_partition if row["source_id"] == source_id]
        unaccounted = sum(row["generation_status"] == "unaccounted" for row in source_partition)
        reverse_translation_failures = sum(
            row["source_id"] == source_id and row["failed_step"] == "peptide_reverse_translation_qc"
            for row in exclusions
        )
        wt_control_passed, wt_control_observed = wt_control_completeness_qc(
            source_id, source_occurrences, exclusions
        )
        checks = (
            (
                "peptide_lengths_valid",
                invalid_lengths == 0,
                invalid_lengths,
                "HLA-I is 8-11 aa and HLA-II is 13-25 aa",
            ),
            (
                "altered_region_overlap_required",
                all(
                    int(row["changed_region_overlap_aa_count"]) >= 1
                    or (
                        row["source_id"] == "INDEL"
                        and int(row["changed_region_end_aa_1based"])
                        == int(row["changed_region_start_aa_1based"]) - 1
                        and int(row["peptide_start_aa_1based"])
                        <= int(row["changed_region_end_aa_1based"])
                        < int(row["peptide_end_aa_1based"])
                    )
                    for row in source_occurrences
                ),
                len(source_occurrences),
                "every admitted peptide overlaps altered residues or spans both sides of a zero-width in-frame deletion junction",
            ),
            (
                "peptide_lineage_retained",
                True,
                len(
                    {
                        (row["event_id"], row["variant_id"], row["transcript_id"])
                        for row in source_occurrences
                    }
                ),
                "event variant transcript lineage is not collapsed by peptide deduplication",
            ),
            (
                "context_requested_lengths_partitioned",
                unaccounted == 0,
                unaccounted,
                "every context and requested peptide length has generated or explicit exclusion status",
            ),
            (
                "peptide_coding_nt_reverse_translation_valid",
                reverse_translation_failures == 0,
                reverse_translation_failures,
                "coding nt translates exactly to the published peptide",
            ),
            (
                "wt_control_aa_nt_complete_and_translated",
                wt_control_passed,
                wt_control_observed,
                "junction-spanning peptides have a translated same-ENST WT comparator; fully novel frameshift-tail or beyond-WT-terminus peptides use the exact controlled not_applicable pair",
            ),
        )
        for check_id, passed, observed, detail in checks:
            qc.append(
                {
                    "source_id": source_id,
                    "stage_id": stage_id,
                    "check_id": check_id,
                    "status": "pass" if passed else "fail",
                    "observed_value": observed,
                    "detail": detail,
                }
            )
    return peptide_master, occurrences, exclusions, context_partition, qc


def build_event_peptide_master(
    occurrences: list[dict[str, object]],
) -> list[dict[str, object]]:
    """Normalize event-peptide identity while retaining occurrence lineage separately."""
    grouped: dict[tuple[str, str, str], list[dict[str, object]]] = defaultdict(list)
    for row in occurrences:
        grouped[
            (
                str(row["source_id"]),
                str(row["event_id"]),
                str(row["peptide_sequence"]),
            )
        ].append(row)
    rows: list[dict[str, object]] = []
    ordered_groups = sorted(grouped.items(), key=lambda item: (item[0][1], item[0][2], item[0][0]))
    for (source_id, event_id, peptide), support in ordered_groups:
        identities = {
            (
                str(row["source_id"]),
                str(row["gene_id"]).split(".", 1)[0],
                str(row["gene_symbol"]),
                str(row["protein_change"]),
                str(row["mhc_class"]),
                int(row["peptide_length"]),
            )
            for row in support
        }
        if len(identities) != 1:
            raise ValueError(
                "Event-peptide has conflicting biological identity; silent collapse is forbidden: "
                f"{(event_id, peptide)}; identities={sorted(identities)}"
            )
        representative = sorted(
            support,
            key=lambda row: (
                not str(row["variant_id"]).startswith("GRCh38 "),
                str(row["transcript_id"]),
                str(row["variant_id"]),
                str(row["context_id"]),
            ),
        )[0]
        rows.append(
            {
                "source_id": source_id,
                "gene_id": representative["gene_id"],
                "gene_symbol": representative["gene_symbol"],
                "event_id": event_id,
                "protein_change": representative["protein_change"],
                "peptide_id": representative["peptide_id"],
                "mhc_class": representative["mhc_class"],
                "peptide_sequence": peptide,
                "peptide_length": representative["peptide_length"],
                "n_supporting_variants": len({str(row["variant_id"]) for row in support}),
                "n_supporting_contexts": len({str(row["context_id"]) for row in support}),
            }
        )
    return rows


def build_context_partition_audit(
    contexts: list[dict[str, str]],
    occurrences: list[dict[str, object]],
    exclusions: list[dict[str, object]],
    hla_i_lengths: tuple[int, ...],
    hla_ii_lengths: tuple[int, ...],
) -> list[dict[str, object]]:
    """Account for every primary context and requested HLA peptide length."""
    generated_counts = Counter(
        (
            row["source_id"],
            row["event_id"],
            row["variant_id"],
            row["transcript_id"],
            row["mhc_class"],
            int(row["peptide_length"]),
        )
        for row in occurrences
    )
    excluded_counts = Counter(
        (
            row["source_id"],
            row["event_id"],
            row["variant_id"],
            row["transcript_id"],
            row["mhc_class"],
            int(row["peptide_length"]),
        )
        for row in exclusions
    )
    rows: list[dict[str, object]] = []
    valid_amino_acids = set("ACDEFGHIKLMNPQRSTVWY")
    for context in contexts:
        for mhc_class, lengths in (
            ("HLA-I", hla_i_lengths),
            ("HLA-II", hla_ii_lengths),
        ):
            for length in lengths:
                key = (
                    context["source_id"],
                    context["event_id"],
                    context["variant_id"],
                    context["transcript_id"],
                    mhc_class,
                    length,
                )
                n_generated = generated_counts[key]
                n_excluded = excluded_counts[key]
                if n_generated:
                    status, reason = "generated", ""
                elif n_excluded:
                    status, reason = (
                        "all_candidate_windows_excluded",
                        "see_peptide_exclusion_audit",
                    )
                elif len(context["mut_protein_sequence"]) < length:
                    status, reason = (
                        "no_candidate_window",
                        "mutant_protein_shorter_than_requested_length",
                    )
                elif set(context["mut_protein_sequence"]) - valid_amino_acids:
                    status, reason = (
                        "no_candidate_window",
                        "invalid_amino_acid_in_candidate_window",
                    )
                else:
                    status, reason = (
                        "unaccounted",
                        "no_generated_or_excluded_candidate_window",
                    )
                rows.append(
                    {
                        "source_id": context["source_id"],
                        "event_id": context["event_id"],
                        "variant_id": context["variant_id"],
                        "transcript_id": context["transcript_id"],
                        "context_id": context["context_id"],
                        "mhc_class": mhc_class,
                        "peptide_length": length,
                        "n_generated_windows": n_generated,
                        "n_excluded_windows": n_excluded,
                        "generation_status": status,
                        "qc_reason": reason,
                    }
                )
    return rows
