# Biological logic | Retained introns | S1 Event and transcript interpretation
# Count GTEx tissues with median TPM >1 for the exact retained isoform.
# Vital-tissue expression takes precedence as class VI.
# Class IV requires at most three expressed tissues and a maximum <5 TPM, evaluated outside
# Testis and stomach when either target group is expressed.
# Incomplete profiles remain unknown.
# Only classes I–IV can pass.

"""Mechanical copy of the validated TAA GTEx tier kernel; tested for parity."""

from __future__ import annotations

import math

from typing import Mapping, Sequence


# Parameters: identical to GTEx_V11_GENCODE_v47_tier_contract_v2.0

EXPRESSED_TPM_THRESHOLD = 1.0

CLASS_IV_MAX_TPM_EXCLUSIVE = 5.0

CLASS_IV_MAX_TISSUE_COUNT_INCLUSIVE = 3

ALLOWED_JOIN_STATES = frozenset(
    {"matched_exact_version", "matched_unique_stable_enst_version_mismatch"}
)

ALLOWED_PRIMARY_TIERS = frozenset({"Class I", "Class II", "Class III", "Class IV"})


def _finite(value: object) -> float | None:
    try:
        number = float(str(value))
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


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
