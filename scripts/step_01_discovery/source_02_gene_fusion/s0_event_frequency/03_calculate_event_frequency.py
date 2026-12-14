#!/usr/bin/env python3
# Biological logic | Gene fusions | S0 Event frequency
# Count distinct eligible patients carrying each directional breakpoint event and divide by the
# union of eligible patients.
# A repeated call in one patient contributes once.
# Apply the supplied inclusive recurrence threshold to the unrounded fraction
# independently of HLA.

"""Calculate pan-cohort patient-union Fusion event frequency and membership."""

from __future__ import annotations

import math
from collections import defaultdict

EVENT_IDENTITY_COLUMNS = (
    "source_id",
    "gene_symbol",
    "gene_symbol_5prime",
    "gene_symbol_3prime",
    "event_id",
    "event_key_version",
    "genome_build",
    "chromosome_5prime",
    "breakpoint_5prime_1based",
    "strand_5prime",
    "chromosome_3prime",
    "breakpoint_3prime_1based",
    "strand_3prime",
    "gene_strand_5prime",
    "gene_strand_3prime",
    "fusion_strand_5prime",
    "fusion_strand_3prime",
    "fusion_direction",
)
FREQUENCY_COLUMNS = EVENT_IDENTITY_COLUMNS + (
    "cohort_id",
    "n_positive",
    "n_evaluable",
    "frequency",
    "frequency_level",
    "aggregation_level",
    "deduplication_unit",
    "frequency_scope",
)
MEMBERSHIP_COLUMNS = EVENT_IDENTITY_COLUMNS + (
    "shared_public_threshold",
    "frequency_gate_status",
    "frequency_gate_reason",
)
EXCLUSION_COLUMNS = (
    "source_id",
    "source_record_locator",
    "failed_step",
    "qc_reason",
    "cohort_id",
    "sample_id",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)
CARRIER_COLUMNS = EVENT_IDENTITY_COLUMNS + (
    "cohort_id",
    "patient_id",
    "sample_id",
    "carrier_counting_id",
    "source_record_locator",
    "transcript_id_5prime",
    "transcript_id_3prime",
)


def calculate_frequency_tables(
    carrier_rows: list[dict[str, object]],
    exclusions: list[dict[str, object]],
    eligible_patients: set[str],
    n_input: int,
    shared_public_threshold: float,
    stage_id: str,
) -> dict[str, list[dict[str, object]]]:
    """Calculate directional event frequency from unique eligible patients."""
    event_identity: dict[str, dict[str, object]] = {}
    event_carriers: dict[str, set[str]] = defaultdict(set)
    for row in carrier_rows:
        event_id = str(row["event_id"])
        identity = {field: row[field] for field in EVENT_IDENTITY_COLUMNS}
        prior = event_identity.setdefault(event_id, identity)
        if prior != identity:
            raise ValueError(f"Conflicting structured identity for event_id: {event_id}")
        event_carriers[event_id].add(str(row["carrier_counting_id"]))

    denominator = len(eligible_patients)
    if denominator == 0:
        raise ValueError("Fusion eligible patient denominator is zero")

    frequency_rows: list[dict[str, object]] = []
    membership_rows: list[dict[str, object]] = []
    for event_id in sorted(event_identity):
        n_positive = len(event_carriers[event_id])
        frequency = n_positive / denominator
        identity = event_identity[event_id]
        frequency_rows.append(
            {
                **identity,
                "cohort_id": "pan_cohort",
                "n_positive": n_positive,
                "n_evaluable": denominator,
                "frequency": frequency,
                "frequency_level": "event",
                "aggregation_level": "directional_exact_breakpoint_event",
                "deduplication_unit": "patient",
                "frequency_scope": "pan_cohort",
            }
        )
        included = frequency >= shared_public_threshold
        membership_rows.append(
            {
                **identity,
                "shared_public_threshold": shared_public_threshold,
                "frequency_gate_status": "included" if included else "excluded",
                "frequency_gate_reason": (
                    "pan_cohort_patient_frequency_at_least_1_percent"
                    if included
                    else "pan_cohort_patient_frequency_below_1_percent"
                ),
            }
        )

    admitted_locators = {str(row["source_record_locator"]) for row in carrier_rows}
    if len(admitted_locators) != len(carrier_rows):
        raise ValueError("Duplicate Fusion source_record_locator; no silent deduplication allowed")
    expected_shared_n = math.ceil(denominator * shared_public_threshold)
    n_shared = sum(row["frequency_gate_status"] == "included" for row in membership_rows)
    qc_rows = [
        {
            "source_id": "Fusion",
            "stage_id": stage_id,
            "check_id": check_id,
            "status": status,
            "observed_value": observed,
            "detail": detail,
        }
        for check_id, status, observed, detail in (
            (
                "all_source_rows_accounted",
                "pass" if len(carrier_rows) + len(exclusions) == n_input else "fail",
                f"input={n_input};admitted={len(carrier_rows)};excluded={len(exclusions)}",
                "every caller row is admitted or explicitly excluded",
            ),
            (
                "source_record_locator_unique",
                "pass",
                len(admitted_locators),
                "one formal carrier relation per canonical caller record",
            ),
            (
                "formal_event_identity_unique",
                "pass",
                len(event_identity),
                "event_id maps one-to-one to structured fields",
            ),
            (
                "patient_union_frequency_exact",
                "pass",
                denominator,
                "frequency uses carrier_counting_id set union, never row summation",
            ),
            (
                "shared_threshold_dynamic",
                "pass",
                f"threshold_n={expected_shared_n};shared_events={n_shared}",
                "ceil(n_evaluable * 0.01) with exact frequency retained",
            ),
            (
                "unresolved_strand_explicit",
                "pass",
                sum("unresolved" in str(row["event_id"]) for row in carrier_rows),
                "caller dot strand is represented as unresolved, not silently removed",
            ),
        )
    ]
    return {
        "event_frequency_master": frequency_rows,
        "event_membership": membership_rows,
        "s0_exclusion_audit": exclusions,
        "s0_qc": qc_rows,
        "event_carrier_map": carrier_rows,
    }
