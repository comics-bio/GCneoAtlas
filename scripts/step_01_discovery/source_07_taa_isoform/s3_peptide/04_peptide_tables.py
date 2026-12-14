# Biological logic | Tumor-associated isoforms | S3 Peptide generation
# Collapse identical sequences in the peptide master while retaining every source
# occurrence and coding position.
# Check that the event and transcript keys trace back to a validated source context.
# Repeated protein windows are distinct positions, not independent recurrent events.

"""Build TAA S3 peptide entities and audit source-context lineage."""

from __future__ import annotations

from typing import Callable, Mapping, Sequence

EVIDENCE_BOUNDARY = "non_mutant_taa_isoform_candidate_peptide"


def build_peptide_master(
    occurrences: Sequence[Mapping[str, object]],
) -> list[dict[str, object]]:
    """Collapse occurrences to unique sequence entities without losing lineage rows."""
    unique: dict[tuple[str, str, int], dict[str, object]] = {}
    for row in occurrences:
        key = (
            str(row["source_id"]),
            str(row["peptide_sequence"]),
            int(row["peptide_length"]),
        )
        unique.setdefault(
            key,
            {
                "source_id": key[0],
                "peptide_sequence": key[1],
                "peptide_length": key[2],
                "mhc_class": "HLA-I",
                "evidence_boundary": EVIDENCE_BOUNDARY,
            },
        )
    return sorted(
        unique.values(),
        key=lambda row: (str(row["peptide_sequence"]), int(row["peptide_length"])),
    )


def source_context_partition(
    contexts: Sequence[object],
    occurrences: Sequence[Mapping[str, object]],
    exclusions: Sequence[Mapping[str, object]],
) -> dict[str, int]:
    """Prove that every source context is represented exactly once by pass or fail."""
    source_rows = [
        context
        for context in contexts
        if getattr(context, "transcript_role") == "source_transcript"
    ]
    input_keys = [
        (str(getattr(context, "event_id")), str(getattr(context, "transcript_id")))
        for context in source_rows
    ]
    occurrence_keys = {(str(row["event_id"]), str(row["transcript_id"])) for row in occurrences}
    exclusion_keys = {(str(row["event_id"]), str(row["transcript_id"])) for row in exclusions}
    input_set = set(input_keys)
    covered = occurrence_keys | exclusion_keys
    mismatch_count = (
        len(input_keys)
        - len(input_set)
        + len(input_set.symmetric_difference(covered))
        + len(occurrence_keys & exclusion_keys)
    )
    return {
        "n_input": len(input_keys),
        "n_covered": len(covered),
        "n_key_mismatches": mismatch_count,
    }


def audit_occurrence_lineage(
    contexts: Sequence[object],
    occurrences: Sequence[Mapping[str, object]],
    peptide_master: Sequence[Mapping[str, object]],
    peptide_lengths: Sequence[int],
    translate_cds: Callable[..., str],
) -> dict[str, int]:
    """Audit coordinates, exact AA/NT round-trip, context FK, and entity closure."""
    allowed_lengths = set(int(value) for value in peptide_lengths)
    contexts_by_key = {
        (
            str(getattr(context, "event_id")),
            str(getattr(context, "transcript_id")),
        ): context
        for context in contexts
        if getattr(context, "transcript_role") == "source_transcript"
    }
    invalid_lengths = 0
    aa_nt_mismatches = 0
    orphan_occurrences = 0
    occurrence_master_keys: set[tuple[str, str, int]] = set()
    for row in occurrences:
        length = int(row["peptide_length"])
        invalid_lengths += length not in allowed_lengths
        key = (str(row["event_id"]), str(row["transcript_id"]))
        context = contexts_by_key.get(key)
        if context is None:
            orphan_occurrences += 1
            continue
        start0 = int(row["peptide_start_aa_1based"]) - 1
        end0 = int(row["peptide_end_aa_1based"])
        protein = str(getattr(context, "protein_sequence"))
        cds_nt = str(getattr(context, "cds_nt"))
        expected_peptide = protein[start0:end0]
        expected_coding_nt = cds_nt[start0 * 3 : end0 * 3]
        translated = translate_cds(
            expected_coding_nt,
            force_start_methionine=(start0 == 0 and "non_ATG_start" in getattr(context, "tags")),
            mitochondrial=getattr(context, "seqid") in {"chrM", "MT", "M"},
        )
        observed_peptide = str(row["peptide_sequence"])
        observed_coding_nt = str(row["peptide_coding_nt"])
        aa_nt_mismatches += (
            start0 < 0
            or end0 > len(protein)
            or end0 - start0 != length
            or len(expected_coding_nt) != length * 3
            or expected_peptide != observed_peptide
            or expected_coding_nt != observed_coding_nt
            or translated != observed_peptide
        )
        occurrence_master_keys.add((str(row["source_id"]), observed_peptide, length))

    master_keys = [
        (
            str(row["source_id"]),
            str(row["peptide_sequence"]),
            int(row["peptide_length"]),
        )
        for row in peptide_master
    ]
    master_mismatches = (
        len(master_keys)
        - len(set(master_keys))
        + len(set(master_keys).symmetric_difference(occurrence_master_keys))
        + sum(
            str(row.get("mhc_class", "")) != "HLA-I"
            or str(row.get("evidence_boundary", "")) != EVIDENCE_BOUNDARY
            for row in peptide_master
        )
    )
    return {
        "invalid_lengths": invalid_lengths,
        "aa_nt_mismatches": aa_nt_mismatches,
        "orphan_occurrences": orphan_occurrences,
        "master_lineage_mismatches": master_mismatches,
    }
