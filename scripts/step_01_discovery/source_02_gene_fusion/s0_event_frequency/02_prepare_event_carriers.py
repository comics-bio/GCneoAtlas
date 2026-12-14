#!/usr/bin/env python3
# Biological logic | Gene fusions | S0 Event frequency
# Convert eligible caller records into carrier rows with a study, patient,
# directional event and source locator.
# Preserve the full eligible patient set even when a patient contributes no passing fusion.
# Record rejected calls separately so recurrence can be reconstructed from the retained evidence.

"""Prepare one Fusion carrier relation per admitted caller record.

Input grain: one canonical fusion-caller event in one sample.
Output grain: one source record linked to its eligible patient and structured
directional exact-breakpoint event identity.
"""

from __future__ import annotations

import importlib
from pathlib import Path

import pandas as pd

SOURCE_RECORDS = importlib.import_module("01_source_records")
attach_lineage = SOURCE_RECORDS.attach_lineage
formal_event_fields = SOURCE_RECORDS.formal_event_fields
load_patient_lineage = SOURCE_RECORDS.load_patient_lineage
patient_mapping_path = SOURCE_RECORDS.patient_mapping_path
source_config = SOURCE_RECORDS.source_config
source_record_locator = SOURCE_RECORDS.source_record_locator
validate_event_master = SOURCE_RECORDS.validate_event_master


def normalized_transcript(value: object, partner_symbol: object = "") -> str:
    """Retain explicit intergenic partners and normalize caller missing tokens."""
    text = str(value or "").strip()
    if text == ".":
        return "intergenic" if str(partner_symbol or "").strip().lower() == "intergenic" else ""
    return text


def prepare_event_carriers() -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    set[str],
    dict[str, Path],
    int,
]:
    """Read declared cohorts and prepare patient-level carrier relations."""
    config = source_config()
    input_paths: dict[str, Path] = {}
    carrier_rows: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    eligible_patients: set[str] = set()
    source_locators: set[str] = set()
    n_input = 0

    for source in config.to_dict("records"):
        cohort_id = str(source["cohort_id"])
        lineage = load_patient_lineage(source)
        for row in lineage.to_dict("records"):
            eligible_patients.add(f"{cohort_id}::{str(row['patient_id']).strip()}")

        for field in (
            "event_master",
            "junction_master",
            "epitope_master",
            "eligibility_manifest",
            "canonicalization_audit",
        ):
            input_paths[f"{cohort_id}_{field}"] = Path(str(source[field]))
        input_paths[f"{cohort_id}_patient_mapping"] = patient_mapping_path(cohort_id)

        events = pd.read_csv(source["event_master"], sep="\t", dtype=str).fillna("")
        validate_event_master(events, f"{cohort_id} event master")
        cohort_locator_values = list(events["fusion_id"].astype(str).str.strip())
        cohort_locators = set(cohort_locator_values)
        if len(cohort_locators) != len(cohort_locator_values):
            raise ValueError(
                f"Fusion source_record_locator is not globally unique within {cohort_id}"
            )
        duplicate_locators = sorted(source_locators & cohort_locators)
        if duplicate_locators:
            raise ValueError(
                f"Fusion source_record_locator is not globally unique: {duplicate_locators[:5]}"
            )
        source_locators.update(cohort_locators)
        n_input += len(events)
        events = attach_lineage(events, lineage, f"{cohort_id} event master")

        for _, row in events.iterrows():
            locator = str(row.get("fusion_id", "")).strip() or (
                f"{cohort_id}|{str(row.get('sample_id', '')).strip()}|"
                f"{str(row.get('canonicalization_key', '')).strip()}"
            )
            try:
                identity = formal_event_fields(row)
                locator = source_record_locator(row)
                patient_id = str(row.get("patient_id", "")).strip()
                sample_id = str(row.get("sample_id", "")).strip()
                if not patient_id or not sample_id:
                    raise ValueError("blank patient_id or sample_id after protected mapping")
                carrier_rows.append(
                    {
                        **identity,
                        "cohort_id": cohort_id,
                        "patient_id": patient_id,
                        "sample_id": sample_id,
                        "carrier_counting_id": f"{cohort_id}::{patient_id}",
                        "source_record_locator": locator,
                        "transcript_id_5prime": normalized_transcript(
                            row.get("transcript_id1", ""),
                            identity["gene_symbol_5prime"],
                        ),
                        "transcript_id_3prime": normalized_transcript(
                            row.get("transcript_id2", ""),
                            identity["gene_symbol_3prime"],
                        ),
                    }
                )
            except (TypeError, ValueError) as error:
                exclusions.append(
                    {
                        "source_id": "Fusion",
                        "source_record_locator": locator,
                        "failed_step": "formal_event_identity",
                        "qc_reason": str(error),
                        "cohort_id": cohort_id,
                        "sample_id": str(row.get("sample_id", "")).strip(),
                    }
                )

    return carrier_rows, exclusions, eligible_patients, input_paths, n_input
