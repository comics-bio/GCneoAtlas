# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Match GTEx by exact transcript version or a unique stable ENST, recording a version change.
# Ambiguous joins and incomplete profiles remain unknown.
# Count expression at median TPM >1 and check vital tissues first.
# For class IV require at most three expressed tissues and maximum TPM <5, using off-target
# tissues when Testis or stomach is expressed.
# Only classes I–IV pass.

"""Stage-local exact transcript GTEx join and normal-tissue safety tiers."""

from __future__ import annotations

import csv
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Mapping, Sequence

PRIMARY_FREQUENCY_CUTOFF = 0.10
PRIMARY_TUMOR_TPM_CUTOFF = 10.0
EXPRESSED_TPM_THRESHOLD = 1.0
CLASS_IV_MAX_TPM_EXCLUSIVE = 5.0
CLASS_IV_MAX_TISSUE_COUNT_INCLUSIVE = 3
ALLOWED_JOIN_STATES = frozenset(
    {"matched_exact_version", "matched_unique_stable_enst_version_mismatch"}
)
ALLOWED_PRIMARY_TIERS = frozenset({"Class I", "Class II", "Class III", "Class IV"})
VERSIONED_ENST_PATTERN = re.compile(r"^(ENST[0-9]+)\.([0-9]+)$")
GTEX_PROFILE_HEADER = (
    "transcript_id_versioned",
    "gtex_tissue_detail",
    "median_tpm",
    "data_complete",
    "annotation_release",
    "source_resource_id",
    "expression_method",
    "expression_method_version",
)
GTEX_VOCABULARY_HEADER = (
    "gtex_tissue_detail",
    "normalized_group",
    "is_vital_group",
    "is_testis",
    "is_stomach",
    "mapping_status",
    "mapping_source",
)
GTEX_ADAPTER_STAGE_ID = "TAA_input_adapter_GTEx_V11"
GTEX_TIER_CONTRACT_HEADER = (
    "priority",
    "tier_id",
    "tier_label",
    "predicate_id",
    "vital_groups",
    "target_groups",
    "max_tpm_exclusive",
    "max_tissue_count_inclusive",
    "data_complete_required",
)
EXPECTED_VITAL_GROUPS = (
    "Heart",
    "Brain",
    "Liver",
    "Kidney",
    "Pancreas",
    "Pituitary",
    "Blood",
    "Spleen",
    "Bone Marrow",
    "Nerve",
    "Muscle",
    "Blood Vessel",
)


def _finite(value: object) -> float | None:
    try:
        number = float(str(value))
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _strict_bool(value: object) -> bool:
    text = str(value).strip().lower()
    if text in {"true", "1"}:
        return True
    if text in {"false", "0"}:
        return False
    raise ValueError(f"Invalid strict GTEx boolean: {value}")


def build_gtex_index(gtex_ids: Sequence[str]) -> dict[str, tuple[str, ...]]:
    by_stable: dict[str, list[str]] = defaultdict(list)
    for identifier in gtex_ids:
        match = VERSIONED_ENST_PATTERN.fullmatch(str(identifier))
        if match:
            by_stable[match.group(1)].append(str(identifier))
    return {stable: tuple(values) for stable, values in by_stable.items()}


def resolve_join(source_id: str, index: Mapping[str, Sequence[str]]) -> tuple[str, str | None]:
    source = VERSIONED_ENST_PATTERN.fullmatch(str(source_id))
    if source is None:
        return "invalid_source_transcript_id", None
    matches = tuple(index.get(source.group(1), ()))
    if not matches:
        return "unmatched_stable_enst_absent_in_gtex_gencode_v47", None
    if len(matches) > 1:
        unique = set(matches)
        if unique == {source_id}:
            return "collision_multiple_gtex_records_exact_version", None
        if len(unique) == 1:
            return "collision_multiple_gtex_records_stable_version", None
        return "collision_multiple_gtex_versions", None
    return (
        ("matched_exact_version", matches[0])
        if matches[0] == source_id
        else ("matched_unique_stable_enst_version_mismatch", matches[0])
    )


def load_gtex_profiles(profile_path: Path) -> tuple[dict[str, str], dict[str, tuple[str, ...]]]:
    """Stream a provenance-closed GTEx long profile into one safety summary per ENST."""
    from scripts.step_01_discovery.shared.tissues import (
        GTEX_RELEASE,
        require_gtex_panel,
        tissue_rows,
    )

    vocabulary_rows = tissue_rows()
    details = [row["gtex_tissue_detail"] for row in vocabulary_rows]
    if not details or any(not detail for detail in details) or len(details) != len(set(details)):
        raise ValueError("GTEx tissue vocabulary is empty or duplicated")
    vocabulary = {row["gtex_tissue_detail"]: row for row in vocabulary_rows}
    summaries: dict[str, str] = {}
    current_id = ""
    current_records: list[dict[str, object]] = []

    def close_profile() -> None:
        if not current_id:
            return
        profile_details = tuple(str(row["gtex_tissue_detail"]) for row in current_records)
        require_gtex_panel(profile_details)
        if current_id in summaries:
            raise ValueError(f"Non-contiguous duplicate GTEx transcript profile: {current_id}")
        summaries[current_id] = classify_safety(current_records, "matched_exact_version")

    with Path(profile_path).open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != GTEX_PROFILE_HEADER:
            raise ValueError("Exact GTEx structured profile schema mismatch")
        for row_number, row in enumerate(reader, start=2):
            if row["annotation_release"] != GTEX_RELEASE:
                raise ValueError(f"Unexpected GTEx annotation release at row {row_number}")
            transcript_id = row["transcript_id_versioned"]
            if VERSIONED_ENST_PATTERN.fullmatch(transcript_id) is None:
                raise ValueError(f"Invalid GTEx versioned ENST at row {row_number}")
            detail = row["gtex_tissue_detail"]
            vocab = vocabulary.get(detail)
            if vocab is None or vocab["mapping_status"] != "approved":
                raise ValueError(f"Unapproved GTEx tissue at row {row_number}: {detail}")
            tpm = _finite(row["median_tpm"])
            if tpm is None or tpm < 0:
                raise ValueError(f"Invalid GTEx median TPM at row {row_number}")
            if current_id and transcript_id != current_id:
                close_profile()
                current_records = []
            current_id = transcript_id
            current_records.append(
                {
                    **row,
                    "median_tpm": tpm,
                    "data_complete": _strict_bool(row["data_complete"]),
                    "normalized_group": vocab["normalized_group"],
                    "is_vital_group": _strict_bool(vocab["is_vital_group"]),
                    "is_testis": _strict_bool(vocab["is_testis"]),
                    "is_stomach": _strict_bool(vocab["is_stomach"]),
                    "mapping_status": vocab["mapping_status"],
                    "mapping_source": vocab["mapping_source"],
                }
            )
    close_profile()
    if not summaries:
        raise ValueError("GTEx structured profile contains no transcript records")
    return summaries, build_gtex_index(tuple(summaries))


def classify_safety(records: Sequence[Mapping[str, object]], join_status: str) -> str:
    """Apply Class VI, I, II, III, IV, V in that strict priority order."""
    if join_status not in ALLOWED_JOIN_STATES or not records:
        return "safety_unknown"
    if any(row.get("data_complete") is not True for row in records):
        return "safety_unknown"
    expressed_groups: set[str] = set()
    vital_groups: set[str] = set()
    expressed_count = 0
    max_tpm = 0.0
    off_target_count = 0
    max_off_target_tpm = 0.0
    for row in records:
        tpm = _finite(row.get("median_tpm"))
        if tpm is None or tpm < 0 or row.get("mapping_status") != "approved":
            return "safety_unknown"
        max_tpm = max(max_tpm, tpm)
        if tpm <= EXPRESSED_TPM_THRESHOLD:
            continue
        expressed_count += 1
        group = str(row.get("normalized_group"))
        expressed_groups.add(group)
        if row.get("is_vital_group") is True:
            vital_groups.add(group)
        if row.get("is_testis") is not True and row.get("is_stomach") is not True:
            off_target_count += 1
            max_off_target_tpm = max(max_off_target_tpm, tpm)
    if vital_groups:
        return "Class VI"
    if expressed_count == 0:
        return "Class I"
    if expressed_groups == {"Testis"}:
        return "Class II"
    if expressed_groups == {"Stomach"}:
        return "Class III"
    if (
        expressed_groups & {"Testis", "Stomach"}
        and max_off_target_tpm < CLASS_IV_MAX_TPM_EXCLUSIVE
        and off_target_count <= CLASS_IV_MAX_TISSUE_COUNT_INCLUSIVE
    ):
        return "Class IV"
    if (
        max_tpm < CLASS_IV_MAX_TPM_EXCLUSIVE
        and expressed_count <= CLASS_IV_MAX_TISSUE_COUNT_INCLUSIVE
    ):
        return "Class IV"
    return "Class V"


def annotate_gtex_membership(
    transcript_id: str,
    profiles: Mapping[str, str | Sequence[Mapping[str, object]]],
    index: Mapping[str, Sequence[str]],
) -> dict[str, object]:
    join_status, matched = resolve_join(transcript_id, index)
    profile = profiles.get(matched or "", ())
    if isinstance(profile, str):
        safety = profile if join_status in ALLOWED_JOIN_STATES else "safety_unknown"
    else:
        safety = classify_safety(profile, join_status)
    return {
        "gtex_transcript_id": matched or "not_available",
        "gtex_join_status": join_status,
        "gtex_safety_class": safety,
        "gtex_safety_membership": safety in ALLOWED_PRIMARY_TIERS,
        "gtex_rule_version": "GTEx_V11_GENCODE_v47_tier_contract_v2.0",
    }


def primary_membership_failures(
    frequency: float,
    median_tumor_tpm_positive: object,
    safety: str,
    transcript_type: str,
    cds_length_nt: int,
) -> tuple[str, ...]:
    """Return every failed primary-membership gate in stable evaluation order."""
    tumor = _finite(median_tumor_tpm_positive)
    failures: list[str] = []
    if frequency < PRIMARY_FREQUENCY_CUTOFF:
        failures.append("recurrence_frequency_below_0.10")
    if tumor is None or tumor <= PRIMARY_TUMOR_TPM_CUTOFF:
        failures.append("positive_tumor_median_tpm_not_gt_10")
    if transcript_type != "protein_coding":
        failures.append("transcript_biotype_not_protein_coding")
    if int(cds_length_nt) <= 0:
        failures.append("cds_length_nt_not_positive")
    if safety not in ALLOWED_PRIMARY_TIERS:
        failures.append("gtex_safety_not_class_I_IV")
    return tuple(failures)


def primary_membership(
    frequency: float,
    median_tumor_tpm_positive: object,
    safety: str,
    transcript_type: str,
    cds_length_nt: int,
) -> bool:
    return not primary_membership_failures(
        frequency,
        median_tumor_tpm_positive,
        safety,
        transcript_type,
        cds_length_nt,
    )
