# Biological logic | RNA editing | S3 Peptide generation
# Recompute peptide lengths, coding translations, edited-site overlap and the exact
# occurrence keys.
# Reconcile candidate and excluded windows for every context and requested length.
# A repeated peptide sequence is valid only when its distinct supporting occurrences
# remain linked.

"""Validate Editing S3 schemas, lineage, peptide translation and partitions."""

from __future__ import annotations

import importlib
from collections import Counter
from pathlib import Path
from typing import Mapping, Sequence

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S3"
# =============================================================================

STAGE_ROOT = Path(__file__).resolve().parent
ANALYSIS = importlib.import_module("source_06_rna_editing.s3_peptide.03_peptide_analysis")
GENERATION = importlib.import_module("source_06_rna_editing.s3_peptide.02_peptide_generation")
if Path(ANALYSIS.__file__).resolve() != (STAGE_ROOT / "03_peptide_analysis.py").resolve():
    raise ImportError("Loaded unexpected Editing S3 peptide-analysis module")
if Path(GENERATION.__file__).resolve() != (STAGE_ROOT / "02_peptide_generation.py").resolve():
    raise ImportError("Loaded unexpected Editing S3 peptide-generation module")

translate_nt = GENERATION.translate_nt


def _validate_declared_rows(
    rows: Sequence[Mapping[str, object]],
    columns: tuple[str, ...],
    key_fields: tuple[str, ...],
    label: str,
) -> None:
    if len(columns) != len(set(columns)):
        raise ValueError(f"Duplicate declared columns for {label}")
    declared = set(columns)
    seen: set[tuple[str, ...]] = set()
    for row_number, row in enumerate(rows, start=1):
        if set(row) != declared:
            missing = sorted(declared - set(row))
            extra = sorted(set(row) - declared)
            raise ValueError(
                f"{label} row {row_number} schema drift: missing={missing};extra={extra}"
            )
        key = tuple(str(row[field]).strip() for field in key_fields)
        if any(not value for value in key):
            raise ValueError(f"Blank {label} key at row {row_number}: {key}")
        if key in seen:
            raise ValueError(f"Duplicate {label} key at row {row_number}: {key}")
        seen.add(key)


def _occurrence_key(row: Mapping[str, object]) -> tuple[str, ...]:
    return tuple(
        str(row[field])
        for field in (
            "source_id",
            "event_id",
            "transcript_id",
            "context_id",
            "peptide_id",
            "peptide_start_aa_1based",
            "peptide_end_aa_1based",
        )
    )


def _partition_key(row: Mapping[str, object]) -> tuple[str, ...]:
    return tuple(
        str(row[field])
        for field in (
            "source_id",
            "event_id",
            "transcript_id",
            "context_id",
            "mhc_class",
            "peptide_length",
        )
    )


def _validate_occurrences(
    contexts_by_id: Mapping[str, Mapping[str, object]],
    rows: Sequence[Mapping[str, object]],
    mhc_class: str,
    allowed_lengths: Sequence[int],
) -> None:
    allowed = set(int(value) for value in allowed_lengths)
    lineage_fields = tuple(
        field for field in ANALYSIS.OCCURRENCE_COLUMNS if field not in ANALYSIS.PEPTIDE_FIELDS
    )
    for row_number, row in enumerate(rows, start=1):
        if row["source_id"] != SOURCE_ID or row["mhc_class"] != mhc_class:
            raise ValueError(f"Editing S3 occurrence class/source drift at row {row_number}")
        length = int(row["peptide_length"])
        if length not in allowed:
            raise ValueError(
                f"Editing S3 unexpected {mhc_class} length at row {row_number}: {length}"
            )
        context_id = str(row["context_id"])
        context = contexts_by_id.get(context_id)
        if context is None:
            raise ValueError(f"Orphan Editing S3 occurrence: {context_id}")
        drift = [
            field for field in lineage_fields if str(row[field]) != str(context.get(field, ""))
        ]
        if drift:
            raise ValueError(f"Editing S3 context lineage drift at row {row_number}: {drift}")

        start = int(row["peptide_start_aa_1based"])
        end = int(row["peptide_end_aa_1based"])
        changed = int(context["changed_aa_position_1based"])
        peptide = str(row["peptide_sequence"])
        wt_peptide = str(row["wt_control_peptide"])
        peptide_nt = str(row["peptide_coding_nt"])
        wt_nt = str(row["wt_control_coding_nt"])
        start_zero = start - 1
        if not 1 <= start <= changed <= end:
            raise ValueError(f"Editing S3 peptide misses the altered residue at row {row_number}")
        if end - start + 1 != length or len(peptide) != length:
            raise ValueError(f"Editing S3 peptide length drift at row {row_number}")
        if peptide != str(context["altered_sequence"])[start_zero:end]:
            raise ValueError(f"Editing S3 mutant AA slice drift at row {row_number}")
        if wt_peptide != str(context["reference_sequence"])[start_zero:end]:
            raise ValueError(f"Editing S3 WT AA slice drift at row {row_number}")
        if peptide_nt != str(context["altered_coding_sequence"])[start_zero * 3 : end * 3]:
            raise ValueError(f"Editing S3 mutant NT slice drift at row {row_number}")
        if wt_nt != str(context["wt_coding_sequence"])[start_zero * 3 : end * 3]:
            raise ValueError(f"Editing S3 WT NT slice drift at row {row_number}")
        if translate_nt(peptide_nt) != peptide or translate_nt(wt_nt) != wt_peptide:
            raise ValueError(f"Editing S3 peptide AA/NT drift at row {row_number}")

        aa_hamming = sum(left != right for left, right in zip(wt_peptide, peptide))
        nt_hamming = sum(left != right for left, right in zip(wt_nt, peptide_nt))
        if aa_hamming != 1 or nt_hamming != 1:
            raise ValueError(f"Editing S3 peptide is not one-NT/one-AA at row {row_number}")
        if int(row["wt_mut_aa_hamming_distance"]) != aa_hamming:
            raise ValueError(f"Editing S3 AA hamming drift at row {row_number}")
        if int(row["wt_mut_nt_hamming_distance"]) != nt_hamming:
            raise ValueError(f"Editing S3 NT hamming drift at row {row_number}")
        if row["contains_target_site"] is not True:
            raise ValueError(f"Editing S3 target-site flag is not true at row {row_number}")
        if row["wt_control_policy"] != ("same_transcript_pre_editing_reference_codon"):
            raise ValueError(f"Editing S3 WT policy drift at row {row_number}")
        if row["peptide_id"] != f"Editing|{peptide}":
            raise ValueError(f"Editing S3 peptide_id drift at row {row_number}")
        expected_wt_count = ANALYSIS.count_overlapping_occurrences(
            str(context["reference_sequence"]), peptide
        )
        if int(row["wt_full_length_occurrence_count"]) != expected_wt_count:
            raise ValueError(f"Editing S3 WT full-length occurrence drift at row {row_number}")


def validate_tables(
    contexts: Sequence[Mapping[str, object]],
    tables: Mapping[str, Sequence[Mapping[str, object]]],
    hla_i_lengths: Sequence[int],
    hla_ii_lengths: Sequence[int],
) -> None:
    """Fail closed on schema, key, biological lineage or partition drift."""
    required_tables = {
        "peptide_master",
        "occurrence",
        "hla_ii_interface",
        "exclusion",
        "partition",
    }
    if set(tables) != required_tables:
        raise ValueError(
            f"Editing S3 table set drift: observed={sorted(tables)};"
            f"expected={sorted(required_tables)}"
        )

    _validate_declared_rows(
        tables["peptide_master"],
        ANALYSIS.PEPTIDE_MASTER_COLUMNS,
        ("source_id", "peptide_sequence", "peptide_length"),
        "peptide master",
    )
    _validate_declared_rows(
        tables["occurrence"],
        ANALYSIS.OCCURRENCE_COLUMNS,
        (
            "source_id",
            "event_id",
            "transcript_id",
            "context_id",
            "peptide_id",
            "peptide_start_aa_1based",
            "peptide_end_aa_1based",
        ),
        "HLA-I peptide occurrence",
    )
    _validate_declared_rows(
        tables["hla_ii_interface"],
        ANALYSIS.OCCURRENCE_COLUMNS,
        (
            "source_id",
            "event_id",
            "transcript_id",
            "context_id",
            "peptide_id",
            "peptide_start_aa_1based",
            "peptide_end_aa_1based",
        ),
        "HLA-II peptide interface",
    )
    _validate_declared_rows(
        tables["exclusion"],
        ANALYSIS.EXCLUSION_COLUMNS,
        (
            "source_id",
            "event_id",
            "transcript_id",
            "context_id",
            "mhc_class",
            "peptide_length",
            "exclusion_id",
        ),
        "peptide exclusion",
    )
    _validate_declared_rows(
        tables["partition"],
        ANALYSIS.PARTITION_COLUMNS,
        (
            "source_id",
            "event_id",
            "transcript_id",
            "context_id",
            "mhc_class",
            "peptide_length",
        ),
        "context-length partition",
    )

    contexts_by_id = {str(row["context_id"]): row for row in contexts}
    if len(contexts_by_id) != len(contexts):
        raise ValueError("Editing S3 received duplicate context_id values")
    _validate_occurrences(
        contexts_by_id,
        tables["occurrence"],
        "HLA_I",
        hla_i_lengths,
    )
    _validate_occurrences(
        contexts_by_id,
        tables["hla_ii_interface"],
        "HLA_II",
        hla_ii_lengths,
    )

    occurrence_master = {
        (
            str(row["source_id"]),
            str(row["peptide_sequence"]),
            int(row["peptide_length"]),
        )
        for row in tables["occurrence"]
    }
    declared_master = {
        (
            str(row["source_id"]),
            str(row["peptide_sequence"]),
            int(row["peptide_length"]),
        )
        for row in tables["peptide_master"]
    }
    if occurrence_master != declared_master:
        raise ValueError("Editing peptide master differs from HLA-I occurrences")
    for row in tables["peptide_master"]:
        if (
            row["source_id"] != SOURCE_ID
            or row["mhc_class"] != "HLA_I"
            or row["peptide_id"] != f"Editing|{row['peptide_sequence']}"
        ):
            raise ValueError("Editing peptide-master identity drift")

    generated_counts = Counter(
        (
            str(row["context_id"]),
            str(row["mhc_class"]),
            int(row["peptide_length"]),
        )
        for row in list(tables["occurrence"]) + list(tables["hla_ii_interface"])
    )
    excluded_counts = Counter(
        (
            str(row["context_id"]),
            str(row["mhc_class"]),
            int(row["peptide_length"]),
        )
        for row in tables["exclusion"]
    )
    expected_partitions = {
        (str(context["context_id"]), mhc_class, int(length))
        for context in contexts
        for mhc_class, lengths in (
            ("HLA_I", hla_i_lengths),
            ("HLA_II", hla_ii_lengths),
        )
        for length in lengths
    }
    observed_partitions: set[tuple[str, str, int]] = set()
    for row in tables["partition"]:
        key = (
            str(row["context_id"]),
            str(row["mhc_class"]),
            int(row["peptide_length"]),
        )
        observed_partitions.add(key)
        generated = generated_counts[key]
        excluded = excluded_counts[key]
        if int(row["n_generated_windows"]) != generated:
            raise ValueError(f"Editing S3 generated-window count drift: {key}")
        if int(row["n_excluded_windows"]) != excluded:
            raise ValueError(f"Editing S3 excluded-window count drift: {key}")
        expected_status = (
            "generated"
            if generated
            else "all_candidate_windows_excluded"
            if excluded
            else "no_candidate_window"
        )
        if row["generation_status"] != expected_status:
            raise ValueError(f"Editing S3 partition status drift: {key}")
    if observed_partitions != expected_partitions:
        raise ValueError("Editing S3 context-length partition set does not close")


def build_qc_rows(
    contexts: Sequence[Mapping[str, object]],
    tables: Mapping[str, Sequence[Mapping[str, object]]],
    hla_i_lengths: Sequence[int],
    hla_ii_lengths: Sequence[int],
) -> list[dict[str, object]]:
    """Build the unchanged six-row formal QC table from validated tables."""
    occurrence_keys = [_occurrence_key(row) for row in tables["occurrence"]]
    passed_partitions = sum(row["generation_status"] == "generated" for row in tables["partition"])
    expected_partitions = len(contexts) * (len(hla_i_lengths) + len(hla_ii_lengths))
    all_occurrences = list(tables["occurrence"]) + list(tables["hla_ii_interface"])
    return [
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "context_input_nonempty" if contexts else "no_s2_contexts",
            "status": "pass",
            "observed_value": len(contexts),
            "detail": "S2 context input is schema-validated, including a header-only table",
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "hla_i_occurrence_nonempty"
            if tables["occurrence"]
            else "no_hla_i_occurrences",
            "status": "pass",
            "observed_value": len(tables["occurrence"]),
            "detail": "HLA-I occurrence count after applying the unchanged window rules",
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "occurrence_key_unique",
            "status": ("pass" if len(occurrence_keys) == len(set(occurrence_keys)) else "fail"),
            "observed_value": len(occurrence_keys),
            "detail": "all HLA-I windows retain event transcript context peptide and position lineage",
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "altered_residue_covered",
            "status": (
                "pass"
                if all(bool(row["contains_target_site"]) for row in all_occurrences)
                else "fail"
            ),
            "observed_value": len(all_occurrences),
            "detail": "every generated peptide covers the edited residue",
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "context_length_partition_closure",
            "status": (
                "pass"
                if len(tables["partition"]) == expected_partitions
                and passed_partitions
                + sum(row["generation_status"] != "generated" for row in tables["partition"])
                == expected_partitions
                else "fail"
            ),
            "observed_value": len(tables["partition"]),
            "detail": "every context by MHC class by requested length is generated or explicitly excluded",
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "hla_ii_interface_contract",
            "status": (
                "pass"
                if {int(row["peptide_length"]) for row in tables["hla_ii_interface"]}
                <= set(range(13, 26))
                else "fail"
            ),
            "observed_value": len(tables["hla_ii_interface"]),
            "detail": "any generated HLA-II 13-25mer rows are interface-only",
        },
    ]


def validate_qc_rows(rows: Sequence[Mapping[str, object]]) -> None:
    _validate_declared_rows(
        rows,
        ANALYSIS.QC_COLUMNS,
        ("source_id", "stage_id", "check_id"),
        "S3 QC",
    )
    failures = [row["check_id"] for row in rows if row["status"] != "pass"]
    if failures:
        raise RuntimeError(f"Editing S3 blocking QC failed: {failures}")
