# Biological logic | Neojunctions | S4 Reference and risk assessment
# Apply the WT and GENCODE sequence filters before the canonical and additional UniProt screens.
# Distinguish an additional-only match from a sequence already excluded earlier.
# A query skipped after a prior hit cannot be counted as a negative result in the
# later reference.

"""04: Ordered WT-pool and UniProt S4 risk tables."""

from __future__ import annotations

from collections.abc import Mapping

import pandas as pd

# ======================== PARAMETERS ========================
SOURCE_ID = "Splicing"
STAGE_ID = "S4"
RISK_REFERENCE = (
    "same_reconstruction_WT_then_all_gene_GENCODE_v49_protein_coding_pool_then_"
    "UniProt_canonical_human_then_UniProt_additional_human_isoforms"
)
EVIDENCE_BOUNDARY = (
    "exact-AA self-risk annotation only; GENCODE translation membership is "
    "reference-model evidence, not normal expression or stable translation; "
    "absence of an exact match does not establish safety"
)
OCCURRENCE_KEY = (
    "source_id",
    "event_id",
    "reconstruction_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
)
ADDITIONAL_AUDIT_COLUMNS = (
    "peptide",
    "peptide_length",
    "additional_isoform_exact_match",
    "additional_isoform_match_count",
    "additional_isoform_accessions",
    "additional_isoform_record_ids",
    "filter_effect",
)
# ============================================================


def _match_value(match: object, field: str, default: object) -> object:
    return getattr(match, field, default)


def build_s4_tables(
    detail_with_wt: pd.DataFrame,
    wt_transcript_pool_matches: Mapping[tuple[str, str], object],
    canonical_matches: Mapping[str, object],
    additional_isoform_matches: Mapping[str, object],
) -> dict[str, pd.DataFrame]:
    """Apply the formal ordered self-risk gate to every HLA-I occurrence."""
    detail = detail_with_wt.copy()
    missing = sorted(
        set(OCCURRENCE_KEY + ("wt_pool_gene_id", "wt_protein", "wt_exact_match"))
        - set(detail.columns)
    )
    if missing:
        raise ValueError(f"S4 detail missing fields: {missing}")
    if not detail.empty and detail.loc[:, list(OCCURRENCE_KEY)].duplicated().any():
        raise ValueError("S4 detail contains duplicate formal HLA-I occurrences")

    peptides = detail["peptide_sequence"].astype(str)
    gene_peptide_keys = pd.Series(
        list(zip(detail["wt_pool_gene_id"].astype(str), peptides, strict=True)),
        index=detail.index,
        dtype="object",
    )
    same_reconstruction_wt_exact = detail["wt_exact_match"].astype(bool)
    wt_pool_match_keys = set(wt_transcript_pool_matches)
    wt_pool_only_exact = (~same_reconstruction_wt_exact) & gene_peptide_keys.isin(
        wt_pool_match_keys
    )
    wt_pool_exact = same_reconstruction_wt_exact | wt_pool_only_exact
    canonical_match_peptides = set(canonical_matches)
    canonical_exact = (~wt_pool_exact) & peptides.isin(canonical_match_peptides)
    after_canonical = (~wt_pool_exact) & (~canonical_exact)
    additional_hit_peptides = set(additional_isoform_matches)
    additional_reached = after_canonical & peptides.isin(additional_hit_peptides)
    additional_exclusion_peptides = set(peptides.loc[additional_reached])
    retained = after_canonical & (~additional_reached)

    if int(
        same_reconstruction_wt_exact.sum()
        + wt_pool_only_exact.sum()
        + canonical_exact.sum()
        + additional_reached.sum()
        + retained.sum()
    ) != len(detail):
        raise RuntimeError("S4 ordered risk partition is incomplete")

    additional_rows: list[dict[str, object]] = []
    # Only queried peptides enter this audit; prior exclusions are not negatives.
    after_canonical_peptides = sorted(set(peptides.loc[after_canonical]))
    for peptide in after_canonical_peptides:
        match = additional_isoform_matches.get(peptide)
        match_count = int(_match_value(match, "match_count", 0))
        accessions = tuple(_match_value(match, "accessions", ()))
        record_ids = tuple(_match_value(match, "record_ids", ()))
        if match_count > 0:
            filter_effect = "hard_exclusion_exact_self_match"
        else:
            filter_effect = "no_exact_match_no_exclusion"
        additional_rows.append(
            {
                "peptide": peptide,
                "peptide_length": len(peptide),
                "additional_isoform_exact_match": match_count > 0,
                "additional_isoform_match_count": match_count,
                "additional_isoform_accessions": ";".join(accessions),
                "additional_isoform_record_ids": ";".join(record_ids),
                "filter_effect": filter_effect,
            }
        )
    additional_audit = pd.DataFrame(
        additional_rows,
        columns=list(ADDITIONAL_AUDIT_COLUMNS),
    )

    self_status = pd.Series("no_exact_self_match_detected", index=detail.index, dtype="object")
    evidence = pd.Series("no_exact_self_match_detected", index=detail.index, dtype="object")
    membership_status = pd.Series("included", index=detail.index, dtype="object")
    self_status.loc[additional_reached] = "additional_human_isoform_exact_match"
    evidence.loc[additional_reached] = "uniprot_additional_human_isoform_exact_match"
    membership_status.loc[additional_reached] = "excluded"
    self_status.loc[canonical_exact] = "canonical_human_proteome_exact_match"
    evidence.loc[canonical_exact] = "uniprot_canonical_human_proteome_exact_match"
    membership_status.loc[canonical_exact] = "excluded"
    self_status.loc[wt_pool_only_exact] = "gencode_wt_transcript_pool_exact_match"
    evidence.loc[wt_pool_only_exact] = "gencode_v49_wt_transcript_pool_exact_match"
    membership_status.loc[wt_pool_only_exact] = "excluded"
    self_status.loc[same_reconstruction_wt_exact] = "same_reconstruction_wt_exact_match"
    evidence.loc[same_reconstruction_wt_exact] = "same_reconstruction_wt_protein_exact_match"
    membership_status.loc[same_reconstruction_wt_exact] = "excluded"

    occurrence_columns = [
        column
        for column in detail.columns
        if column not in {"wt_pool_gene_id", "wt_protein", "wt_exact_match"}
    ]
    risk = detail.loc[:, occurrence_columns].copy()
    risk["risk_reference"] = RISK_REFERENCE
    risk["risk_annotation_result"] = self_status
    risk["risk_annotation_evidence"] = evidence
    risk["wt_exact_match"] = same_reconstruction_wt_exact
    risk["uniprot_canonical_exact_match"] = canonical_exact
    # Match the formal S4 contract: this field identifies the additional-only
    # hard-exclusion set after the preceding WT and canonical gates.
    risk["additional_isoform_exact_match"] = peptides.isin(additional_exclusion_peptides)
    risk["self_risk_status"] = self_status
    risk["evidence_boundary"] = EVIDENCE_BOUNDARY

    membership = detail.loc[:, occurrence_columns].copy()
    membership["self_risk_status"] = self_status
    membership["candidate_membership_status"] = membership_status
    membership["candidate_membership_reason"] = evidence

    additional_conflicts = set(peptides.loc[retained]) & additional_exclusion_peptides
    wt_pool_conflicts = set(gene_peptide_keys.loc[retained]) & wt_pool_match_keys
    partition_ok = len(risk) == len(detail) and not wt_pool_conflicts and not additional_conflicts
    qc = pd.DataFrame(
        [
            {
                "source_id": SOURCE_ID,
                "stage_id": STAGE_ID,
                "check_id": "ordered_risk_partition_complete",
                "status": "pass" if partition_ok else "fail",
                "observed_value": len(risk),
                "detail": (
                    "each HLA-I occurrence enters same-reconstruction WT, GENCODE WT "
                    "transcript-pool, canonical, additional-isoform, or retained partition"
                ),
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": STAGE_ID,
                "check_id": "wt_transcript_pool_exact_match_exclusion",
                "status": "pass" if not wt_pool_conflicts else "fail",
                "observed_value": len(set(gene_peptide_keys.loc[wt_pool_only_exact])),
                "detail": (
                    "all-gene GENCODE v49 protein-coding reference-pool exact "
                    "matches are excluded across reconstruction-specific occurrences"
                ),
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": STAGE_ID,
                "check_id": "additional_isoform_exact_match_exclusion",
                "status": "pass" if not additional_conflicts else "fail",
                "observed_value": len(additional_exclusion_peptides),
                "detail": (
                    "additional UniProt human isoform exact matches are excluded "
                    "after the same-WT and canonical filters"
                ),
            },
        ]
    )
    return {
        "risk_annotation": risk,
        "candidate_membership": membership,
        "additional_isoform_audit": additional_audit,
        "qc": qc,
    }
