# Biological logic | Retained introns | S4 Reference and risk assessment
# Assign RI membership from exclusionary UniProt canonical and additional hits after their
# origins have been assessed.
# A match explained solely by the same retained interval is permissible.
# Other or unresolved origins exclude the relevant candidate occurrence.

"""RI S4 membership from exclusionary UniProt canonical/additional hits only."""

import pandas as pd

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "RI"
STAGE_ID = "S4"
RISK_REFERENCE = (
    "UniProt_canonical_then_additional;RI_origin_review;no_GENCODE_or_paired_WT_subtraction"
)
EVIDENCE_BOUNDARY = "Exact sequence and origin annotation; neither source identity nor absence of other matches establishes normal-tissue safety, translation or presentation."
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


def build_s4_tables(detail, canonical_matches, additional_isoform_matches):
    """Partition occurrences after classifying each reference hit's genomic origin."""
    assert set(OCCURRENCE_KEY) <= set(detail.columns)
    assert not detail.duplicated(list(OCCURRENCE_KEY)).any()
    peptides = detail.peptide_sequence.astype(str)
    canonical = peptides.isin(canonical_matches)
    additional = (~canonical) & peptides.isin(additional_isoform_matches)
    retained = ~(canonical | additional)
    status = pd.Series("no_other_UniProt_exact_match_detected", index=detail.index)
    reason = status.copy()
    status.loc[canonical] = "canonical_human_proteome_other_origin_match"
    reason.loc[canonical] = "uniprot_canonical_other_or_unresolved_origin_exact_match"
    status.loc[additional] = "additional_human_isoform_other_origin_match"
    reason.loc[additional] = "uniprot_additional_other_or_unresolved_origin_exact_match"
    risk = detail.copy()
    risk["risk_reference"] = RISK_REFERENCE
    risk["risk_annotation_result"] = status
    risk["risk_annotation_evidence"] = reason
    risk["uniprot_canonical_exact_match"] = canonical
    risk["additional_isoform_exact_match"] = peptides.isin(additional_isoform_matches)
    risk["self_risk_status"] = status
    risk["evidence_boundary"] = EVIDENCE_BOUNDARY
    membership = detail.copy()
    membership["self_risk_status"] = status
    membership["candidate_membership_status"] = retained.map({True: "included", False: "excluded"})
    membership["candidate_membership_reason"] = reason
    additional_rows = []
    for peptide in sorted(set(peptides)):
        match = additional_isoform_matches.get(peptide)
        count = match.match_count if match else 0
        additional_rows.append(
            dict(
                peptide=peptide,
                peptide_length=len(peptide),
                additional_isoform_exact_match=count > 0,
                additional_isoform_match_count=count,
                additional_isoform_accessions=";".join(match.accessions) if match else "",
                additional_isoform_record_ids=";".join(match.record_ids) if match else "",
                filter_effect="not_reached_prior_canonical_exclusion"
                if peptide in canonical_matches
                else (
                    "hard_exclusion_other_or_unresolved_origin"
                    if count
                    else "no_exclusionary_match"
                ),
            )
        )
    conflicts = set(peptides.loc[retained]) & (
        set(canonical_matches) | set(additional_isoform_matches)
    )
    qc = pd.DataFrame(
        [
            dict(
                source_id=SOURCE_ID,
                stage_id=STAGE_ID,
                check_id="uniprot_only_origin_partition",
                status="pass"
                if not conflicts
                and int(canonical.sum() + additional.sum() + retained.sum()) == len(detail)
                else "fail",
                observed_value=len(detail),
                detail="Only non-RI or unresolved UniProt hits exclude; no paired WT or GENCODE peptide gate.",
            )
        ]
    )
    return dict(
        risk_annotation=risk,
        candidate_membership=membership,
        additional_isoform_audit=pd.DataFrame(additional_rows, columns=ADDITIONAL_AUDIT_COLUMNS),
        qc=qc,
    )
