# Biological logic | Annotated splice junctions | S4 Reference and risk assessment
# Use gene-resolved evidence to exclude cross-gene exact matches and record
# unresolved reference identities.
# Pass same-gene native matches to the subsequent origin assessment.
# At this point gene identity alone cannot establish whether a matching peptide spans
# the target junction.

"""04: Ordered WT-pool and UniProt S4 risk tables."""

from __future__ import annotations

from collections.abc import Mapping

import pandas as pd

# ======================== PARAMETERS ========================
SOURCE_ID = "Annotated_SJ"
STAGE_ID = "S4"
RISK_REFERENCE = "GENCODE_v49_and_gene_resolved_UniProt_cross_gene_exact_AA"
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
    canonical_matches: Mapping[tuple[str, str], object],
    additional_isoform_matches: Mapping[tuple[str, str], object],
    uniprot_hits: pd.DataFrame | None = None,
) -> dict[str, pd.DataFrame]:
    """Exclude only cross-gene exact hits; retain native same-gene matches.

    Decisions stay at source gene x peptide x occurrence. A peptide can be
    attributed to multiple events, and those occurrence mappings are preserved.
    """
    detail = detail_with_wt.copy()
    required = set(OCCURRENCE_KEY + ("wt_pool_gene_id", "wt_protein", "wt_exact_match"))
    if required - set(detail):
        raise ValueError(f"S4 detail missing fields: {sorted(required - set(detail))}")
    if detail.duplicated(list(OCCURRENCE_KEY)).any():
        raise ValueError("S4 contains duplicate formal occurrences")
    keys = pd.Series(
        list(zip(detail.wt_pool_gene_id.astype(str), detail.peptide_sequence.astype(str))),
        index=detail.index,
        dtype=object,
    )
    gencode = keys.isin(set(wt_transcript_pool_matches))
    canonical = keys.isin(set(canonical_matches))
    additional = keys.isin(set(additional_isoform_matches))
    excluded = gencode | canonical | additional
    unresolved_keys = set()
    if uniprot_hits is not None and not uniprot_hits.empty:
        unresolved = uniprot_hits.loc[
            uniprot_hits.gene_relationship.eq("not_evaluable_gene_identity")
        ]
        unresolved_keys = set(zip(unresolved.candidate_gene_id, unresolved.peptide_sequence))
    unresolved = keys.isin(unresolved_keys)
    result = pd.Series("no_cross_gene_exact_match_detected", index=detail.index, dtype=object)
    result.loc[unresolved] = "not_evaluable_unresolved_reference_gene_identity"
    result.loc[additional] = "uniprot_additional_cross_gene_exact_match"
    result.loc[canonical] = "uniprot_canonical_cross_gene_exact_match"
    result.loc[gencode] = "gencode_cross_gene_exact_match"
    occurrence_columns = [
        c for c in detail if c not in {"wt_pool_gene_id", "wt_protein", "wt_exact_match"}
    ]
    risk = detail[occurrence_columns].copy()
    risk["risk_reference"] = RISK_REFERENCE
    risk["risk_annotation_result"] = result
    risk["risk_annotation_evidence"] = result
    risk["wt_exact_match"] = detail.wt_exact_match.astype(bool)  # Descriptive; not a gate.
    risk["gencode_cross_gene_exact_match"] = gencode
    risk["uniprot_canonical_exact_match"] = canonical  # Cross-gene subset in this branch.
    risk["additional_isoform_exact_match"] = additional
    risk["reference_gene_identity_unresolved"] = unresolved
    risk["same_gene_match_policy"] = "retained_native_annotated_peptide"
    risk["junction_specificity_status"] = "not_established_by_cross_gene_filter"
    risk["self_risk_status"] = result
    risk["evidence_boundary"] = EVIDENCE_BOUNDARY
    membership = risk.copy()
    membership["candidate_membership_status"] = excluded.map({True: "excluded", False: "included"})
    membership["candidate_membership_reason"] = result
    rows = []
    for peptide in sorted(set(detail.peptide_sequence)):
        matches = [m for (g, p), m in additional_isoform_matches.items() if p == peptide]
        ids = sorted({i for m in matches for i in m.record_ids})
        accessions = sorted({a for m in matches for a in m.accessions})
        rows.append(
            dict(
                peptide=peptide,
                peptide_length=len(peptide),
                additional_isoform_exact_match=bool(ids),
                additional_isoform_match_count=len(ids),
                additional_isoform_accessions=";".join(accessions),
                additional_isoform_record_ids=";".join(ids),
                filter_effect="cross_gene_occurrence_exclusion"
                if ids
                else "no_resolved_cross_gene_hit",
            )
        )
    additional_audit = pd.DataFrame(rows, columns=ADDITIONAL_AUDIT_COLUMNS)
    cross_keys = (
        set(wt_transcript_pool_matches) | set(canonical_matches) | set(additional_isoform_matches)
    )
    conflicts = set(keys.loc[~excluded]) & cross_keys
    qc = pd.DataFrame(
        [
            dict(
                source_id=SOURCE_ID,
                stage_id=STAGE_ID,
                check_id="cross_gene_risk_partition_complete",
                status="pass" if not conflicts and len(risk) == len(detail) else "fail",
                observed_value=len(detail),
                detail="Same-gene exact matches are retained; all resolved cross-gene hits excluded",
            ),
            dict(
                source_id=SOURCE_ID,
                stage_id=STAGE_ID,
                check_id="unresolved_reference_gene_identity",
                status="warning" if unresolved.any() else "pass",
                observed_value=int(unresolved.sum()),
                detail="Unresolved gene identity is annotated as not evaluable, never as a biological negative",
            ),
        ]
    )
    return {
        "risk_annotation": risk,
        "candidate_membership": membership,
        "additional_isoform_audit": additional_audit,
        "qc": qc,
    }
