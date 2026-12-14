# Biological logic | RNA editing | S4 Reference and risk assessment
# Check that every evaluated S3 occurrence has one consistent membership decision and that WT and
# reference hits agree with the stated exclusion reasons.
# Reconcile retained and excluded rows without counting a peptide repeatedly because it matched
# several reference proteins.

"""Validate Editing S4 schemas, risk relations and membership closure."""

from __future__ import annotations

import importlib
from pathlib import Path
from typing import Mapping, Sequence

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S4"
# =============================================================================

STAGE_ROOT = Path(__file__).resolve().parent
INPUT_DATA = importlib.import_module("source_06_rna_editing.s4_risk_annotation.01_input_data")
ANALYSIS = importlib.import_module("source_06_rna_editing.s4_risk_annotation.03_risk_analysis")
if Path(INPUT_DATA.__file__).resolve() != (STAGE_ROOT / "01_input_data.py").resolve():
    raise ImportError("Loaded unexpected Editing S4 input-data module")
if Path(ANALYSIS.__file__).resolve() != (STAGE_ROOT / "03_risk_analysis.py").resolve():
    raise ImportError("Loaded unexpected Editing S4 risk-analysis module")

QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)


def _validate_declared_rows(
    rows: Sequence[Mapping[str, object]],
    columns: tuple[str, ...],
    key_fields: tuple[str, ...],
    label: str,
) -> None:
    declared = set(columns)
    if len(columns) != len(declared):
        raise ValueError(f"Duplicate declared columns for {label}")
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


def _membership_key(row: Mapping[str, object]) -> tuple[str, ...]:
    return tuple(
        str(row[field])
        for field in (
            "source_id",
            "event_id",
            "transcript_id",
            "peptide_sequence",
        )
    )


def validate_tables(
    occurrences: Sequence[Mapping[str, object]],
    risk: Sequence[Mapping[str, object]],
    membership: Sequence[Mapping[str, object]],
) -> None:
    """Require exact input-to-membership and event-peptide-to-risk closure."""
    _validate_declared_rows(
        risk,
        ANALYSIS.RISK_COLUMNS,
        (
            "source_id",
            "event_id",
            "peptide_sequence",
            "risk_type",
            "risk_reference_id",
        ),
        "Editing S4 risk",
    )
    _validate_declared_rows(
        membership,
        ANALYSIS.MEMBERSHIP_COLUMNS,
        ("source_id", "event_id", "transcript_id", "peptide_sequence"),
        "Editing S4 membership",
    )
    input_by_key = {_membership_key(row): row for row in occurrences}
    membership_by_key = {_membership_key(row): row for row in membership}
    gencode_risk = {
        (r["event_id"], r["peptide_sequence"]): int(r["risk_score"])
        for r in risk
        if r["risk_reference_id"] == "GENCODE_v49_ALL_translations"
    }
    if set(input_by_key) != set(membership_by_key):
        raise ValueError("Editing S4 input-to-membership key relation is not closed")
    for key, row in membership_by_key.items():
        source = input_by_key[key]
        lineage_drift = [
            field
            for field in INPUT_DATA.OCCURRENCE_COLUMNS
            if str(row[field]) != str(source[field])
        ]
        if lineage_drift:
            raise ValueError(f"Editing S4 membership lineage drift for {key}: {lineage_drift}")
        wt_match = int(str(source["wt_full_length_occurrence_count"])) > 0
        proteome_match = row["normal_risk_status"] in {
            "exact_proteome_match",
            "exact_wt_and_proteome_match",
        }
        gencode_match = gencode_risk.get((row["event_id"], row["peptide_sequence"]), 0) > 0
        expected = "excluded" if wt_match or proteome_match or gencode_match else "included"
        if row["candidate_membership_status"] != expected:
            raise ValueError(f"Editing S4 risk decision drift for {key}")

    expected_risk_keys = {
        (SOURCE_ID, row["event_id"], row["peptide_sequence"], risk_type, reference)
        for row in occurrences
        for risk_type, reference in (
            (
                "exact_wt_context_self_match",
                "Editing_same_reconstruction_WT_protein",
            ),
            (
                "exact_human_proteome_self_match",
                "UniProtKB_reviewed_human_plus_isoforms",
            ),
        )
    }
    observed_risk_keys = {
        (
            row["source_id"],
            row["event_id"],
            row["peptide_sequence"],
            row["risk_type"],
            row["risk_reference_id"],
        )
        for row in risk
    }
    if gencode_risk:
        uniprot_hits = {
            (row["event_id"], row["peptide_sequence"])
            for row in risk
            if row["risk_reference_id"] == "UniProtKB_reviewed_human_plus_isoforms"
            and int(row["risk_score"]) > 0
        }
        expected_risk_keys |= {
            (
                SOURCE_ID,
                row["event_id"],
                row["peptide_sequence"],
                "exact_gencode_translation_match",
                "GENCODE_v49_ALL_translations",
            )
            for row in occurrences
            if int(str(row["wt_full_length_occurrence_count"])) == 0
            and (row["event_id"], row["peptide_sequence"]) not in uniprot_hits
        }
    if expected_risk_keys != observed_risk_keys:
        raise ValueError("Editing S4 event-peptide-to-risk relation is not closed")
    for row in risk:
        detected = row["risk_status"] == "risk_detected"
        if row["risk_status"] not in {"risk_detected", "no_exact_self_match"}:
            raise ValueError("Editing S4 risk_status is outside the formal vocabulary")
        score = int(str(row["risk_score"]))
        occurrences_count = int(str(row["exact_occurrence_count"]))
        if score < 0 or occurrences_count < 0 or detected != (score > 0):
            raise ValueError("Editing S4 risk count/status relation is inconsistent")


def build_qc_rows(
    occurrences: Sequence[Mapping[str, object]],
    membership: Sequence[Mapping[str, object]],
) -> list[dict[str, object]]:
    unique_candidates = {
        (row["event_id"], row["transcript_id"], row["peptide_sequence"]) for row in occurrences
    }
    return [
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "risk_candidate_partition",
            "status": "pass" if len(membership) == len(unique_candidates) else "fail",
            "observed_value": len(membership),
            "detail": (
                "every event-transcript-peptide candidate receives exactly one "
                "membership result; position lineage remains in S3 and S6 mapping"
            ),
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "normal_risk_lineage_present",
            "status": (
                "pass"
                if all(
                    row.get("normal_risk_status") and row.get("normal_risk_reference")
                    for row in membership
                )
                else "fail"
            ),
            "observed_value": len(membership),
            "detail": "normal-risk evidence remains on retained and excluded candidates",
        },
    ]


def validate_qc_rows(rows: Sequence[Mapping[str, object]]) -> None:
    _validate_declared_rows(
        rows,
        QC_COLUMNS,
        ("source_id", "stage_id", "check_id"),
        "Editing S4 QC",
    )
    failed = [str(row["check_id"]) for row in rows if row["status"] != "pass"]
    if failed:
        raise RuntimeError(f"Editing S4 blocking QC failed: {failed}")
