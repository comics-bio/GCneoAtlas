# Biological logic | Retained introns | S1 Event and transcript interpretation
# Read carriers from the current S0 positive sample map.
# Link formal patient IDs to tumor TPM and count each event–patient once.
# Compute each retained ENST's median across that event's positive patients, including zeros.
# Reconcile carrier counts with S0 and report all-tumor medians separately.

"""Actual RI isoform expression in each event's own positive patients."""

import numpy as np
import pandas as pd

# =============================================================================
# Parameters
# =============================================================================
EXPRESSION_POPULATION = "RI_event_positive_patients_pooled_across_studies_including_zeros"
PATIENT_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "gene_id",
    "cohort_id",
    "patient_id",
    "sample_id",
    "ri_positive_patient_tpm",
    "ri_carrier_route",
)


def summarize_positive_patients(patient_expression, expected_counts):
    """Median per event-ENST, with one sample per RI-positive patient and zeros."""
    keys = ["source_id", "event_id", "transcript_id", "gene_id"]
    assert not patient_expression.duplicated(
        ["source_id", "event_id", "transcript_id", "patient_id"]
    ).any()
    values = pd.to_numeric(patient_expression.ri_positive_patient_tpm, errors="raise")
    assert np.isfinite(values).all() and values.ge(0).all()
    rows = patient_expression.assign(ri_positive_patient_tpm=values)
    result = (
        rows.groupby(keys, sort=True)
        .agg(
            ri_n_positive_patients=("patient_id", "nunique"),
            ri_positive_patient_median_tpm=("ri_positive_patient_tpm", "median"),
        )
        .reset_index()
    )
    expected = result.event_id.map(expected_counts)
    assert expected.notna().all() and result.ri_n_positive_patients.eq(expected).all()
    result["ri_expression_population"] = EXPRESSION_POPULATION
    return result


def load_event_positive_expression(s0_root, events, admission, expression):
    """Use the current S0 positive map and the subset of TPM values already read for S1."""
    paths = {"ri_positive_patient_map": s0_root / "07_ri_positive_sample_mapping.tsv"}
    tumor_columns = [col for col in expression.columns if col.endswith(".Tumor_TPM")]
    patient_ids = {col.removesuffix(".Tumor_TPM") for col in tumor_columns}
    if not patient_ids or not pd.to_numeric(events.n_total).eq(len(patient_ids)).all():
        raise ValueError("RI denominator and tumor expression cohort differ")
    carriers = pd.read_csv(
        paths["ri_positive_patient_map"],
        sep="\t",
        dtype=str,
        usecols=["formal_patient_id", "event_id", "tumor_sample_id", "study", "carrier_route"],
    )
    carriers = carriers.loc[carriers.event_id.isin(events.event_id)].rename(
        columns={"formal_patient_id": "patient_id"}
    )
    if (
        carriers.duplicated(["event_id", "patient_id"]).any()
        or not carriers.patient_id.isin(patient_ids).all()
    ):
        raise ValueError("Nonunique or unmatched RI event carriers")
    expected_counts = pd.to_numeric(events.set_index("event_id").n_positive_union)
    observed = carriers.groupby("event_id").patient_id.nunique().reindex(expected_counts.index)
    assert observed.eq(expected_counts).all()
    targets = admission[["transcript_id", "gene_id"]].drop_duplicates()
    assert targets.transcript_id.is_unique
    target_ids = set(targets.transcript_id)
    matrix = expression.set_index("transcript_id")
    assert matrix.index.is_unique and set(matrix.index) == target_ids
    assert matrix.gene_id.eq(targets.set_index("transcript_id").gene_id.reindex(matrix.index)).all()
    values = matrix[tumor_columns]
    assert np.isfinite(values.to_numpy()).all() and (values.to_numpy() >= 0).all()
    long = (
        values.rename_axis("transcript_id")
        .reset_index()
        .melt(id_vars="transcript_id", var_name="patient_id", value_name="ri_positive_patient_tpm")
    )
    long["patient_id"] = long.patient_id.str.removesuffix(".Tumor_TPM")
    rows = admission[["source_id", "event_id", "transcript_id", "gene_id"]].merge(
        carriers, on="event_id", validate="many_to_many"
    )
    rows = rows.merge(long, on=["transcript_id", "patient_id"], how="left", validate="many_to_one")
    rows = rows.rename(
        columns={
            "study": "cohort_id",
            "tumor_sample_id": "sample_id",
            "carrier_route": "ri_carrier_route",
        }
    )
    patient_expression = rows[list(PATIENT_COLUMNS)]
    result = summarize_positive_patients(patient_expression, expected_counts)
    assert len(result) == len(admission)
    return result, patient_expression, paths
