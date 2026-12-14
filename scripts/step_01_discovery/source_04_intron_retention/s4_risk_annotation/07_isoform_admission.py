# Biological logic | Retained introns | S4 Reference and risk assessment
# Recheck the actual retained ENST against the S1 expression and GTEx evidence.
# Median tumor TPM must exceed 1 across event-positive patients and GTEx must be in classes I–IV.
# Apply this decision only to prior survivors so no reference exclusion is reversed.

"""S4 evidence is attached to the actual retained ENST admitted in S1."""

import numpy as np
import pandas as pd

# =============================================================================
# Parameters: RI-specific expression and normal-background rule.
# =============================================================================
from scripts.step_01_discovery.source_04_intron_retention.isoform_rules import PARAMETERS

MIN_TRANSCRIPT_MEDIAN_TPM = float(PARAMETERS["positive_patient_Tumor_median_TPM_exclusive"])
EXPRESSION_POPULATION = PARAMETERS["Tumor_expression_population"]
ALLOWED_GTEX_CLASSES = set(PARAMETERS["GTEx_allowed_classes"].split(";"))
REQUIRED_GENE_TYPE = PARAMETERS["required_gene_type"]
STUDY_COLUMNS = [
    "source_id",
    "transcript_id",
    "gene_id",
    "cohort_id",
    "transcript_median_tpm",
    "n_evaluable",
]
EVENT_COLUMNS = [
    "source_id",
    "event_id",
    "transcript_id",
    "gene_id",
    "n_transcript_expression_studies",
    "ri_n_positive_patients",
    "ri_positive_patient_median_tpm",
    "ri_expression_population",
    "max_study_transcript_median_tpm",
    "transcript_expression_pass",
    "gtex_safety_class",
    "gtex_safety_membership",
    "ri_isoform_admission_pass",
]


def apply_isoform_admission(membership, contexts, admission, study_expression, patient_expression):
    assert not admission.duplicated(["source_id", "event_id", "transcript_id"]).any()
    assert not study_expression.duplicated(["source_id", "transcript_id", "cohort_id"]).any()
    assert contexts.reconstruction_id.is_unique
    admission = admission.copy()
    for column in [
        "transcript_expression_pass",
        "gtex_safety_membership",
        "ri_isoform_admission_pass",
    ]:
        values = admission[column].astype(str).str.lower()
        assert values.isin(["true", "false"]).all()
        admission[column] = values.eq("true")
    study_expression = study_expression.copy()
    study_expression["transcript_median_tpm"] = pd.to_numeric(
        study_expression.transcript_median_tpm, errors="raise"
    )
    study_expression["n_evaluable"] = pd.to_numeric(study_expression.n_evaluable, errors="raise")
    assert (
        np.isfinite(study_expression.transcript_median_tpm).all()
        and study_expression.n_evaluable.gt(0).all()
    )
    observed = contexts[
        ["source_id", "event_id", "transcript_id", "canonical_gene_id", "carrier_patients"]
    ].drop_duplicates()
    assert not observed.duplicated(["source_id", "event_id", "transcript_id"]).any()
    evidence = observed.merge(
        admission, on=["source_id", "event_id", "transcript_id"], how="left", validate="one_to_one"
    )
    assert evidence.gene_id.notna().all() and evidence.gene_id.eq(evidence.canonical_gene_id).all()
    selected_studies = study_expression.loc[
        study_expression.transcript_id.isin(evidence.transcript_id), STUDY_COLUMNS
    ].copy()
    keys = ["source_id", "event_id", "transcript_id", "gene_id"]
    assert not patient_expression.duplicated(
        ["source_id", "event_id", "transcript_id", "patient_id"]
    ).any()
    patient_expression = patient_expression.copy()
    patient_expression["ri_positive_patient_tpm"] = pd.to_numeric(
        patient_expression.ri_positive_patient_tpm, errors="raise"
    )
    assert (
        np.isfinite(patient_expression.ri_positive_patient_tpm).all()
        and patient_expression.ri_positive_patient_tpm.ge(0).all()
    )
    # Independently recompute from the actual event-patient measurements, rather
    # than using template expression or an any-study median as a substitute.
    recomputed = (
        patient_expression.groupby(keys)
        .agg(
            observed_n=("patient_id", "nunique"),
            observed_median=("ri_positive_patient_tpm", "median"),
        )
        .reset_index()
    )
    evidence = evidence.merge(recomputed, on=keys, how="left", validate="one_to_one")
    assert evidence.observed_n.notna().all()
    assert pd.to_numeric(evidence.ri_n_positive_patients).eq(evidence.observed_n).all()
    assert pd.to_numeric(evidence.carrier_patients).eq(evidence.observed_n).all()
    np.testing.assert_allclose(
        pd.to_numeric(evidence.ri_positive_patient_median_tpm),
        evidence.observed_median,
        rtol=0,
        atol=1e-12,
    )
    assert evidence.ri_expression_population.eq(EXPRESSION_POPULATION).all()
    assert evidence.transcript_expression_pass.eq(
        evidence.observed_median.gt(MIN_TRANSCRIPT_MEDIAN_TPM)
    ).all()
    assert evidence.gtex_safety_membership.eq(
        evidence.gtex_safety_class.isin(ALLOWED_GTEX_CLASSES)
    ).all()
    passed = (
        evidence.transcript_expression_pass
        & evidence.gene_type.eq(REQUIRED_GENE_TYPE)
        & evidence.gtex_safety_membership
    )
    assert evidence.ri_isoform_admission_pass.eq(passed).all()
    decision = evidence.set_index(
        ["source_id", "event_id", "transcript_id"]
    ).ri_isoform_admission_pass
    keys = pd.MultiIndex.from_frame(membership[["source_id", "event_id", "transcript_id"]])
    allow = decision.reindex(keys)
    assert allow.notna().all()
    updated = membership.copy()
    before = updated.candidate_membership_status.eq("included")
    rejected = before & ~allow.to_numpy(bool)
    updated.loc[rejected, "candidate_membership_status"] = "excluded"
    updated.loc[rejected, "candidate_membership_reason"] = (
        "actual_RI_isoform_expression_or_GTEx_admission_failed"
    )
    assert updated.loc[~before].equals(membership.loc[~before])
    assert not (updated.candidate_membership_status.eq("included") & ~allow.to_numpy(bool)).any()
    qc = pd.DataFrame(
        [
            dict(
                source_id="RI",
                stage_id="S4",
                check_id="actual_RI_isoform_identity",
                status="pass",
                observed_value=len(evidence),
                detail="S4 actual retained ENST and gene exactly match validated S1 admission.",
            ),
            dict(
                source_id="RI",
                stage_id="S4",
                check_id="RI_positive_patient_Tumor_strict_gt1_GTEx_I_IV",
                status="pass",
                observed_value=int(rejected.sum()),
                detail="Same RI ENST passes pooled event-positive-patient Tumor median >1, protein-coding gene and GTEx I-IV; zeros retained, unknown excluded.",
            ),
            dict(
                source_id="RI",
                stage_id="S4",
                check_id="RI_preserve_self_risk_exclusions",
                status="pass",
                observed_value=int((~before).sum()),
                detail="Existing exact-AA self exclusions are not rescued by expression/GTEx admission.",
            ),
        ]
    )
    return updated, selected_studies, evidence[EVENT_COLUMNS].copy(), qc
