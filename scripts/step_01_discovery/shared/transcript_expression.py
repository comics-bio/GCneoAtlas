# Biological logic | Shared discovery methods
# Calculate transcript TPM medians separately for each study across all registered
# tumor samples, including zeros.
# For the junction S4 gate require >10 TPM in at least one study.
# RI reuses the study summaries for context and applies its own event-positive
# expression criterion.

"""Shared study-level transcript expression gate for the three splice S4 branches."""

import csv
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

# =============================================================================
# Parameters shared by Neojunction, Annotated_SJ and RI
# =============================================================================
TUMOR_MATRIX = Path("data/tumor_transcript_tpm.tsv.gz")
PAIRED_SAMPLES = Path("data/paired_samples.tsv")
MIN_TRANSCRIPT_MEDIAN_TPM = 10.0
EXCLUSION_REASON = "transcript_median_tpm_not_gt10_in_any_study"
# =============================================================================


def require_unique_columns(path):
    """Check the original header before pandas can silently disambiguate duplicate columns."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        columns = next(csv.reader(handle, delimiter="\t"), [])
    if not columns or len(columns) != len(set(columns)):
        raise ValueError(f"Duplicate or absent columns in {path.name}")


def load_transcript_expression(project_root: Path, *, paired_table=None, ri_transcripts=None):
    """Compute each study median on all paired tumors, retaining zero expression."""
    paths = {
        "transcript_expression_cohort": paired_table
        if paired_table is not None
        else project_root / PAIRED_SAMPLES,
        "tumor_expression": project_root / TUMOR_MATRIX,
    }
    samples = pd.read_csv(
        paths["transcript_expression_cohort"],
        sep="\t",
        dtype=str,
        usecols=["study", "patient_id", "sample_role"],
        keep_default_na=False,
    )
    for key in ["study", "patient_id", "sample_role"]:
        samples[key] = samples[key].str.strip()
    samples["sample_role"] = samples.sample_role.str.title()
    if not samples.sample_role.isin(["Tumor", "Normal"]).all():
        raise ValueError("Unknown tissue role in the paired cohort")
    tumors = samples.loc[samples.sample_role.eq("Tumor")]
    if (
        tumors.empty
        or tumors.patient_id.duplicated().any()
        or tumors[["study", "patient_id"]].eq("").any().any()
    ):
        raise ValueError("Expected a unique paired tumor and study per individual")
    groups = {
        study: [f"{p}.Tumor_TPM" for p in sub.patient_id] for study, sub in tumors.groupby("study")
    }
    columns = ["transcript_id", "gene_id"] + [col for group in groups.values() for col in group]
    require_unique_columns(paths["tumor_expression"])
    parts = []
    for frame in pd.read_csv(paths["tumor_expression"], sep="\t", usecols=columns, chunksize=10000):
        # RI also needs carrier-specific values. Retain them only for the selected models.
        if ri_transcripts is None:
            rows = frame[["transcript_id", "gene_id"]].copy()
        else:
            frame = frame.loc[frame.transcript_id.isin(ri_transcripts)]
            if frame.empty:
                continue
            rows = frame.copy()
        for study, group in groups.items():
            values = frame[group].to_numpy(dtype=float)
            if not np.isfinite(values).all() or (values < 0).any():
                raise ValueError("Expected finite nonnegative tumor TPM values")
            rows["median_TPM_" + study] = np.median(values, axis=1)
        parts.append(rows)
    if not parts:
        raise ValueError("No requested transcripts found in the tumor expression matrix")
    expression = pd.concat(parts, ignore_index=True)
    if expression.empty or not expression.transcript_id.is_unique:
        raise ValueError("Expected exactly one expression row per transcript")
    return expression, tumors.groupby("study", sort=True).size(), paths


def apply_transcript_expression_gate(membership, contexts, expression, study_sizes):
    """Retain only occurrences supported by an ENST with any-study median >10."""
    assert expression.transcript_id.is_unique, "Duplicate expression transcript ID"
    assert contexts.reconstruction_id.is_unique, "Duplicate sequence context"
    median_columns = ["median_TPM_" + str(study) for study in study_sizes.index]
    assert study_sizes.gt(0).all() and len(study_sizes) > 0
    identities = contexts[["reconstruction_id", "transcript_id", "canonical_gene_id"]]
    observed = membership[
        ["source_id", "event_id", "transcript_id", "reconstruction_id"]
    ].drop_duplicates()
    observed = observed.merge(
        identities, on=["reconstruction_id", "transcript_id"], how="left", validate="many_to_one"
    )
    assert observed.canonical_gene_id.notna().all(), "Occurrence/context transcript mismatch"
    event_transcripts = observed[
        ["source_id", "event_id", "transcript_id", "canonical_gene_id"]
    ].drop_duplicates()
    assert not event_transcripts.duplicated(["source_id", "event_id", "transcript_id"]).any()
    event_transcripts = event_transcripts.merge(
        expression, on="transcript_id", how="left", validate="many_to_one"
    )
    assert event_transcripts.gene_id.notna().all(), (
        "Mapped transcript missing from expression reference"
    )
    assert event_transcripts.gene_id.eq(event_transcripts.canonical_gene_id).all(), (
        "Transcript/gene mismatch"
    )
    values = event_transcripts[median_columns].to_numpy(dtype=float)
    assert np.isfinite(values).all() and (values >= 0).all(), "Missing or invalid transcript TPM"
    event_transcripts["n_transcript_expression_studies"] = len(study_sizes)
    event_transcripts["n_transcript_expression_studies_gt10"] = (
        values > MIN_TRANSCRIPT_MEDIAN_TPM
    ).sum(axis=1)
    event_transcripts["max_study_transcript_median_tpm"] = values.max(axis=1)
    event_transcripts["transcript_expression_pass"] = (
        event_transcripts.n_transcript_expression_studies_gt10.gt(0)
    )
    passing = set(
        event_transcripts.loc[event_transcripts.transcript_expression_pass, "transcript_id"]
    )
    updated = membership.copy()
    before = updated.candidate_membership_status.eq("included")
    excluded = before & ~updated.transcript_id.isin(passing)
    updated.loc[excluded, "candidate_membership_status"] = "excluded"
    updated.loc[excluded, "candidate_membership_reason"] = EXCLUSION_REASON
    assert not (
        updated.candidate_membership_status.eq("included") & ~updated.transcript_id.isin(passing)
    ).any()

    study_table = (
        event_transcripts[["source_id", "transcript_id", "gene_id"] + median_columns]
        .drop_duplicates()
        .melt(
            id_vars=["source_id", "transcript_id", "gene_id"],
            var_name="cohort_id",
            value_name="transcript_median_tpm",
        )
    )
    study_table["cohort_id"] = study_table.cohort_id.str.removeprefix("median_TPM_")
    study_table["n_evaluable"] = study_table.cohort_id.map(study_sizes)
    study_table["study_transcript_median_tpm_gt10"] = study_table.transcript_median_tpm.gt(
        MIN_TRANSCRIPT_MEDIAN_TPM
    )
    event_table = event_transcripts[
        [
            "source_id",
            "event_id",
            "transcript_id",
            "gene_id",
            "n_transcript_expression_studies",
            "n_transcript_expression_studies_gt10",
            "max_study_transcript_median_tpm",
            "transcript_expression_pass",
        ]
    ].copy()
    sources = membership.source_id.drop_duplicates().tolist()
    assert len(sources) <= 1
    source = sources[0] if sources else "all"
    qc = pd.DataFrame(
        [
            {
                "source_id": source,
                "stage_id": "S4",
                "check_id": "transcript_expression_complete_mapping",
                "status": "pass",
                "observed_value": len(event_table),
                "detail": "All versioned S4-mapped ENSTs have matching reference genes and all-study finite TPM medians.",
            },
            {
                "source_id": source,
                "stage_id": "S4",
                "check_id": "transcript_expression_strict_gt10",
                "status": "pass",
                "observed_value": int(excluded.sum()),
                "detail": "Only expression-passing transcript occurrences remain included; zeros enter each study median; threshold is strictly >10.",
            },
            {
                "source_id": source,
                "stage_id": "S4",
                "check_id": "transcript_expression_preserves_prior_exclusions",
                "status": "pass"
                if updated.loc[~before].equals(membership.loc[~before])
                else "fail",
                "observed_value": int((~before).sum()),
                "detail": "Original self-risk exclusions and all source frequency fields are preserved.",
            },
        ]
    )
    return updated, study_table, event_table, qc
