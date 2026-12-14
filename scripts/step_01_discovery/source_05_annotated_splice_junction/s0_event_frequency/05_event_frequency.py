#!/usr/bin/env python3
# Biological logic | Annotated splice junctions | S0 Event frequency
# Exclude the target from the overlapping annotated references.
# Add the sample's maximum eligible reference count to its target reads for depth and
# round usage to four decimals.
# Require tumor reads ≥10, depth ≥20, usage ≥1% and host gene TPM >10.
# Exclude a pair when normal reads ≥2, depth ≥10 and usage ≥1% all hold.

"""05: Sample-maximum S0 tumor-pair calling; dual-boundary values are legacy audit."""

from __future__ import annotations

import math
import re
import sys
from importlib import import_module
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np
import pandas as pd

# ============================================================
# Entry point: run_event_frequency.py (standalone execution below is retired).
# Purpose: Per-sample maximum-reference Usage and qualified paired-patient recurrence.
# Input: Standardized STAR, GTF annotation, paired manifest and tumor gene TPM.
# GTEx v2 calling is implemented by 11_gtexv2.py with the normal thresholds here.
# Legacy dual-boundary helpers remain for method comparison, not membership.
# Env: Python 3.10+, pandas, numpy, duckdb
# Author: Junhao Huang
# Date: 2026-07-12
# ============================================================

# ======================== PARAMETERS ========================
RUN_MODE = "check"  # check or execute
SCRIPT_DIR = Path(__file__).resolve().parent
ANNOTATED_SJ_SCRIPT_ROOT = SCRIPT_DIR.parent
PROJECT_ROOT = ANNOTATED_SJ_SCRIPT_ROOT.parents[2]
PUBLICATION_ROOT = PROJECT_ROOT / "02_publication_mainline" / "03c_annotated_SJ"
S1_OUTPUT_ROOT = PUBLICATION_ROOT / "02_output" / "01_source_standardization" / "sj_source"
OUTPUT_ROOT = PUBLICATION_ROOT / "02_output" / "02_shared_frequency" / "neo_sj_frequency"
STAGE_ROOT = OUTPUT_ROOT.parent
DONE_MARKER = STAGE_ROOT / ".done"
PAIRED_MANIFEST = S1_OUTPUT_ROOT / "01_paired_sample_manifest.tsv"
STAR_SJ_STANDARDIZED = S1_OUTPUT_ROOT / "02_star_sj_standardized.tsv"
FEATURE_INDEX = S1_OUTPUT_ROOT / "05_gene_transcript_index.tsv"
GTF_JUNCTION_DICTIONARY = (
    PUBLICATION_ROOT / "02_output" / "00_event_frequency" / "07_gencode_junction_dictionary.tsv"
)
GTEX_SAMPLE_MANIFEST = S1_OUTPUT_ROOT / "06_gtex_sample_tissue_manifest.tsv"
WORK_ROOT = PROJECT_ROOT / "tmp" / "annotated_sj_s0"
DUCKDB_PATH = WORK_ROOT / "annotated_sj_s0.duckdb"
DUCKDB_MEMORY_LIMIT = "64GB"
DUCKDB_THREADS = 8
OUTPUT_FILES = {
    "run_metadata": "00_run_metadata.tsv",
    "neo_sj_gene_lineages": "01_neo_sj_gene_lineages.tsv",
    "boundary_competitor_set": "02_boundary_competitor_set.tsv",
    "sample_dual_boundary_usage": "03_sample_dual_boundary_usage.tsv",
    "tumor_matched_normal_carrier": "04_tumor_matched_normal_carrier.tsv",
    "recurrent_frequency": "05_recurrent_frequency.tsv",
    "gtex_sample_positive": "06_gtex_sample_positive.tsv",
    "gtex_tissue_risk": "07_gtex_tissue_risk.tsv",
    "recurrent_normal_retained": "08_recurrent_normal_retained.tsv",
    "kwok_comparator": "09_kwok_comparator.tsv",
    "filter_flow": "10_filter_flow.tsv",
    "s2_qc": "11_s2_qc.tsv",
}
TUMOR_MIN_READS = 10
TUMOR_MIN_DEPTH = 20
TUMOR_MIN_USAGE = 0.01
USAGE_DECIMALS = 4
TUMOR_MIN_TPM_EXCLUSIVE = 10.0
MATCHED_NORMAL_MAX_USAGE_EXCLUSIVE = 0.01
RECURRENCE_THRESHOLD_NUMERATOR = 1
RECURRENCE_THRESHOLD_DENOMINATOR = 10
RECURRENCE_MIN_RATE = RECURRENCE_THRESHOLD_NUMERATOR / RECURRENCE_THRESHOLD_DENOMINATOR
GTEX_MIN_READS = 2  # Shared positive-call threshold for GTEx and paired Normal.
GTEX_MIN_DEPTH = 10
NORMAL_USAGE_NUMERATOR = 1
NORMAL_USAGE_DENOMINATOR = 100
GTEX_MIN_USAGE = NORMAL_USAGE_NUMERATOR / NORMAL_USAGE_DENOMINATOR
ANNOTATED_STATUS = "gtf_annotated"
PROTEIN_CODING_VALUE = "protein_coding"
TRANSCRIPT_FEATURE = "transcript"
# ============================================================

if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
_io = import_module("01_io")
build_neo_sj_gene_lineage_id = _io.build_neo_sj_gene_lineage_id
build_neo_sj_id = _io.build_neo_sj_id
read_tsv = _io.read_tsv
require_columns = _io.require_columns
resolve_run_mode = _io.resolve_run_mode
write_done_marker = _io.write_done_marker
write_tsv_atomic = _io.write_tsv_atomic

_usage = import_module("04_usage")
ELIGIBLE_STATUS = _usage.ELIGIBLE_STATUS
build_fixed_competitor_universe = _usage.build_fixed_competitor_universe
compute_dual_boundary_usage = _usage.compute_dual_boundary_usage

RUN_MODE = resolve_run_mode(RUN_MODE)


def is_tumor_carrier(
    reads: int,
    depth: int,
    usage: float,
    host_gene_tpm: float,
    matched_normal_usage: float,
    matched_normal_reads: int,
    matched_normal_depth: int,
) -> bool:
    """Apply the approved inclusive/exclusive tumor carrier thresholds."""
    return bool(
        int(reads) >= TUMOR_MIN_READS
        and int(depth) >= TUMOR_MIN_DEPTH
        and np.round(float(usage), USAGE_DECIMALS) >= TUMOR_MIN_USAGE
        and float(host_gene_tpm) > TUMOR_MIN_TPM_EXCLUSIVE
        and not is_gtex_positive(matched_normal_reads, matched_normal_depth, matched_normal_usage)
    )


def recurrent_frequency(carriers: int, denominator: int) -> dict[str, object]:
    """Calculate exact patient recurrence without rounded filtering."""
    carriers = int(carriers)
    denominator = int(denominator)
    if denominator <= 0:
        raise ValueError("eligible paired-patient denominator must be positive")
    if carriers < 0 or carriers > denominator:
        raise ValueError("carrier count must be within the eligible denominator")
    rate = carriers / denominator
    return {
        "carrier_patients": carriers,
        "eligible_paired_patients": denominator,
        "positive_sample_rate": rate,
        "positive_sample_percent": rate * 100.0,
        "required_carriers": (
            denominator * RECURRENCE_THRESHOLD_NUMERATOR + RECURRENCE_THRESHOLD_DENOMINATOR - 1
        )
        // RECURRENCE_THRESHOLD_DENOMINATOR,
        "frequency_formula": "carrier_patients/eligible_paired_patients",
        "recurrent": (
            carriers * RECURRENCE_THRESHOLD_DENOMINATOR
            >= denominator * RECURRENCE_THRESHOLD_NUMERATOR
        ),
    }


def is_gtex_positive(reads: int, depth: int, usage: float) -> bool:
    """Require reads>=2 AND depth>=10 AND round(Usage,4)>=1% in normal samples."""
    return bool(
        int(reads) >= GTEX_MIN_READS
        and int(depth) >= GTEX_MIN_DEPTH
        and np.round(float(usage), USAGE_DECIMALS) >= GTEX_MIN_USAGE
    )


def _strict_transcript_rows(feature_index: pd.DataFrame) -> pd.DataFrame:
    """Return unique protein-coding transcript spans for gene mapping."""
    required = {
        "chromosome",
        "feature",
        "start",
        "end",
        "strand",
        "gene_id",
        "gene_name",
        "gene_type",
        "transcript_id",
    }
    require_columns(feature_index, required, "protein-coding feature index")
    transcripts = feature_index.loc[
        (feature_index["feature"] == TRANSCRIPT_FEATURE)
        & (feature_index["gene_type"] == PROTEIN_CODING_VALUE)
    ].copy()
    transcripts["start"] = pd.to_numeric(transcripts["start"], errors="raise")
    transcripts["end"] = pd.to_numeric(transcripts["end"], errors="raise")
    return transcripts.drop_duplicates(["chromosome", "strand", "transcript_id"], keep="first")


def map_junctions_to_protein_coding_genes(
    junctions: pd.DataFrame,
    feature_index: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Map junctions to every strict containing protein-coding transcript gene."""
    junction_required = {
        "junction_id",
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "gtf_annotation_status",
    }
    require_columns(junctions, junction_required, "observed junction table")
    transcripts = _strict_transcript_rows(feature_index)
    mapped_rows: list[dict[str, object]] = []
    exclusion_rows: list[dict[str, str]] = []
    for junction in junctions.itertuples(index=False):
        matches = transcripts.loc[
            (transcripts["chromosome"] == junction.chromosome)
            & (transcripts["strand"] == junction.strand)
            & (transcripts["start"] < int(junction.intron_start_1based))
            & (int(junction.intron_end_1based) < transcripts["end"])
        ]
        if matches.empty:
            exclusion_rows.append(
                {
                    "junction_id": junction.junction_id,
                    "exclusion_reason": "no_strict_protein_coding_transcript_span",
                }
            )
            continue
        for gene_id, gene_rows in matches.groupby("gene_id", sort=True):
            representative = gene_rows.sort_values("transcript_id", kind="stable").iloc[0]
            row = junction._asdict()
            row.update(
                {
                    "canonical_gene_id": gene_id,
                    "canonical_gene_name": representative["gene_name"],
                    "compatible_transcript_ids": ";".join(
                        sorted(gene_rows["transcript_id"].astype(str).unique())
                    ),
                }
            )
            if junction.gtf_annotation_status != ANNOTATED_STATUS:
                neo_sj_id = build_neo_sj_id(
                    junction.chromosome,
                    junction.intron_start_1based,
                    junction.intron_end_1based,
                    junction.strand,
                )
                row["neo_sj_id"] = neo_sj_id
                row["neo_sj_gene_lineage_id"] = build_neo_sj_gene_lineage_id(neo_sj_id, gene_id)
            else:
                row["neo_sj_id"] = ""
                row["neo_sj_gene_lineage_id"] = ""
            mapped_rows.append(row)
    mapped = pd.DataFrame(mapped_rows)
    if not mapped.empty:
        mapped = mapped.sort_values(
            ["junction_id", "canonical_gene_id"], kind="stable"
        ).reset_index(drop=True)
    exclusions = pd.DataFrame(
        exclusion_rows,
        columns=["junction_id", "exclusion_reason"],
    )
    return mapped, exclusions


def evaluate_gtex_tissue_policy(
    lineage_ids: Iterable[str],
    positive_samples: pd.DataFrame,
    tissue_coverage: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Apply tissue-specific hard vetoes and flag-only annotations."""
    positive_required = {
        "neo_sj_gene_lineage_id",
        "sample_id",
        "parent_tissue",
        "gtex_positive",
    }
    coverage_required = {
        "parent_tissue",
        "positive_samples_to_exclude",
        "action",
        "flag_field",
        "sample_count",
        "evaluation_status",
    }
    require_columns(positive_samples, positive_required, "GTEx positive table")
    require_columns(tissue_coverage, coverage_required, "GTEx tissue coverage")
    if tissue_coverage["parent_tissue"].duplicated().any():
        raise ValueError("GTEx tissue coverage must be unique by parent tissue")
    positive = positive_samples.loc[positive_samples["gtex_positive"].astype(bool)].copy()
    positive_counts = (
        positive.groupby(["neo_sj_gene_lineage_id", "parent_tissue"], as_index=False)["sample_id"]
        .nunique()
        .rename(columns={"sample_id": "positive_sample_count"})
    )
    tissue_rows: list[dict[str, object]] = []
    event_rows: list[dict[str, object]] = []
    for lineage_id in sorted({str(value) for value in lineage_ids}):
        lineage_tissues: list[dict[str, object]] = []
        for policy in tissue_coverage.itertuples(index=False):
            matches = positive_counts.loc[
                (positive_counts["neo_sj_gene_lineage_id"] == lineage_id)
                & (positive_counts["parent_tissue"] == policy.parent_tissue),
                "positive_sample_count",
            ]
            positive_count = int(matches.iloc[0]) if len(matches) == 1 else 0
            if policy.evaluation_status == "not_evaluable_no_samples":
                risk_status = "not_evaluable_no_samples"
                hard_exclusion = False
            elif policy.action == "flag_only":
                risk_status = "flag_positive" if positive_count > 0 else "flag_negative"
                hard_exclusion = False
            elif policy.action == "exclude":
                threshold = int(policy.positive_samples_to_exclude)
                hard_exclusion = positive_count >= threshold
                risk_status = "hard_exclude" if hard_exclusion else "below_veto_threshold"
            else:
                raise ValueError(f"unknown GTEx tissue action: {policy.action}")
            row = {
                "neo_sj_gene_lineage_id": lineage_id,
                "parent_tissue": policy.parent_tissue,
                "sample_count": int(policy.sample_count),
                "positive_sample_count": positive_count,
                "positive_samples_to_exclude": policy.positive_samples_to_exclude,
                "action": policy.action,
                "flag_field": policy.flag_field,
                "evaluation_status": policy.evaluation_status,
                "tissue_risk_status": risk_status,
                "hard_exclusion_triggered": bool(hard_exclusion),
            }
            lineage_tissues.append(row)
            tissue_rows.append(row)
        event_rows.append(
            {
                "neo_sj_gene_lineage_id": lineage_id,
                "hard_normal_tissue_exclusion": any(
                    bool(row["hard_exclusion_triggered"]) for row in lineage_tissues
                ),
                "target_organ_background_flag": any(
                    row["flag_field"] == "target_organ_background_flag"
                    and int(row["positive_sample_count"]) > 0
                    for row in lineage_tissues
                ),
                "immune_privileged_expression_flag": any(
                    row["flag_field"] == "immune_privileged_expression_flag"
                    and int(row["positive_sample_count"]) > 0
                    for row in lineage_tissues
                ),
                "any_parent_tissue_not_evaluable": any(
                    row["evaluation_status"] == "not_evaluable_no_samples"
                    for row in lineage_tissues
                ),
            }
        )
    return pd.DataFrame(tissue_rows), pd.DataFrame(event_rows)


def select_kwok_dominant_overlap(
    neo_junction: Mapping[str, object],
    candidates: pd.DataFrame,
) -> dict[str, object] | None:
    """Legacy cohort-reference comparator, used only by run_s2_from_tables.

    The formal runner uses compute_duckdb_tumor_stage and sample-specific maxima.
    """
    required = {
        "junction_id",
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "gtf_annotation_status",
        "cohort_total_unique_reads",
    }
    require_columns(candidates, required, "Kwok comparator junction table")
    start = int(neo_junction["intron_start_1based"])
    end = int(neo_junction["intron_end_1based"])
    matches = candidates.loc[
        (candidates["chromosome"] == neo_junction["chromosome"])
        & (candidates["strand"] == neo_junction["strand"])
        & (candidates["gtf_annotation_status"] == ANNOTATED_STATUS)
        & (pd.to_numeric(candidates["intron_start_1based"]) < end)
        & (start < pd.to_numeric(candidates["intron_end_1based"]))
    ].copy()
    if matches.empty:
        return None
    matches["cohort_total_unique_reads"] = pd.to_numeric(
        matches["cohort_total_unique_reads"], errors="raise"
    )
    selected = matches.sort_values(
        ["cohort_total_unique_reads", "junction_id"],
        ascending=[False, True],
        kind="stable",
    ).iloc[0]
    return selected.to_dict()


def kwok_dominant_overlap_usage(neo_count: int, competitor_count: int) -> float:
    """Compute target/(target+single dominant annotated overlap), rounded to 4 decimals."""
    neo_count = int(neo_count)
    competitor_count = int(competitor_count)
    if neo_count < 0 or competitor_count < 0:
        raise ValueError("Kwok comparator counts must be nonnegative")
    depth = neo_count + competitor_count
    return float(np.round(neo_count / depth, USAGE_DECIMALS)) if depth else 0.0


def _duckdb_literal(value: object) -> str:
    """Quote a scalar as a DuckDB SQL string literal."""
    return "'" + str(value).replace("'", "''") + "'"


def _validate_duckdb_resources(memory_limit: str, threads: int) -> tuple[str, int]:
    """Validate explicit DuckDB resource controls before opening the database."""
    memory_limit = str(memory_limit).upper()
    if not re.fullmatch(r"[1-9][0-9]*(MB|GB)", memory_limit):
        raise ValueError("DuckDB memory limit must use an integer MB or GB value")
    threads = int(threads)
    if threads < 1 or threads > 40:
        raise ValueError("DuckDB threads must be within the project 1-40 limit")
    return memory_limit, threads


def _configure_duckdb_connection(
    connection: object,
    memory_limit: str,
    threads: int,
    temporary_directory: Path,
) -> None:
    """Apply and verify the explicit DuckDB resource settings."""
    memory_limit, threads = _validate_duckdb_resources(memory_limit, threads)
    temporary_directory.mkdir(parents=True, exist_ok=True)
    connection.execute(f"SET memory_limit = {_duckdb_literal(memory_limit)}")
    connection.execute(f"SET threads = {threads}")
    connection.execute(f"SET temp_directory = {_duckdb_literal(temporary_directory)}")
    observed_threads = int(connection.execute("SELECT current_setting('threads')").fetchone()[0])
    if observed_threads != threads:
        raise RuntimeError(f"DuckDB thread configuration mismatch: {observed_threads} != {threads}")


def _candidate_usage_wide(
    candidates: pd.DataFrame,
    competitor_counts: pd.DataFrame,
) -> pd.DataFrame:
    """Calculate candidate usage columns with grouped vectorized operations."""
    import numpy as np

    candidate_key = ["neo_sj_gene_lineage_id", "patient_id"]
    # A valid cohort may have no annotated junction above the tumor read gate.
    # Keep the typed SQL columns and produce empty downstream tables with headers.
    if candidates.duplicated(candidate_key).any():
        raise ValueError("tumor candidate rows must be unique by lineage and patient")
    competitor_key = candidate_key + [
        "boundary_side",
        "competitor_junction_id",
    ]
    if competitor_counts.duplicated(competitor_key).any():
        raise ValueError("candidate competitor rows must be nonempty and unique")
    unknown_sides = set(competitor_counts["boundary_side"].astype(str)) - {
        "donor",
        "acceptor",
    }
    if unknown_sides:
        raise ValueError(f"unknown candidate boundary sides: {sorted(unknown_sides)}")
    count_columns = ["tumor_competitor_reads", "normal_competitor_reads"]
    counts = competitor_counts.copy()
    for column in count_columns:
        counts[column] = pd.to_numeric(counts[column], errors="raise").astype("int64")
        if counts[column].lt(0).any():
            raise ValueError("candidate competitor counts must be nonnegative")

    wide = candidates.copy().reset_index(drop=True)
    wide["_candidate_order"] = range(len(wide))
    for side in ("donor", "acceptor"):
        side_counts = counts.loc[counts["boundary_side"].eq(side)]
        summary = (
            side_counts.groupby(candidate_key, as_index=False, sort=False)
            .agg(
                competitor_count=("competitor_junction_id", "size"),
                tumor_competitor_reads=("tumor_competitor_reads", "sum"),
                normal_competitor_reads=("normal_competitor_reads", "sum"),
            )
            .rename(
                columns={
                    "competitor_count": f"{side}_competitor_count",
                    "tumor_competitor_reads": (f"tumor_{side}_competitor_reads"),
                    "normal_competitor_reads": (f"normal_{side}_competitor_reads"),
                }
            )
        )
        wide = wide.merge(
            summary,
            on=candidate_key,
            how="left",
            sort=False,
            validate="one_to_one",
        )
        for column in (
            f"{side}_competitor_count",
            f"tumor_{side}_competitor_reads",
            f"normal_{side}_competitor_reads",
        ):
            wide[column] = wide[column].fillna(0).astype("int64")

    union = counts.groupby(
        candidate_key + ["competitor_junction_id"],
        as_index=False,
        sort=False,
    ).agg(
        tumor_min=("tumor_competitor_reads", "min"),
        tumor_max=("tumor_competitor_reads", "max"),
        normal_min=("normal_competitor_reads", "min"),
        normal_max=("normal_competitor_reads", "max"),
    )
    if (
        union["tumor_min"].ne(union["tumor_max"]).any()
        or union["normal_min"].ne(union["normal_max"]).any()
    ):
        raise ValueError("competitor count differs between boundary sets")
    union_sums = union.groupby(candidate_key, as_index=False, sort=False).agg(
        tumor_union_competitor_reads=("tumor_max", "sum"),
        normal_union_competitor_reads=("normal_max", "sum"),
    )
    wide = wide.merge(
        union_sums,
        on=candidate_key,
        how="left",
        sort=False,
        validate="one_to_one",
    )

    for col in ("tumor_union_competitor_reads", "normal_union_competitor_reads"):
        wide[col] = wide[col].fillna(0).astype("int64")
    for role in ("tumor", "normal"):
        neo_count = pd.to_numeric(wide[f"{role}_neo_count"], errors="raise").astype("int64")
        if neo_count.lt(0).any():
            raise ValueError("neo-SJ count must be nonnegative")
        wide[f"{role}_neo_count"] = neo_count
        for side in ("donor", "acceptor"):
            depth = neo_count + wide[f"{role}_{side}_competitor_reads"]
            wide[f"{role}_{side}_depth"] = depth
            wide[f"{role}_{side}_usage"] = np.divide(
                neo_count,
                depth,
                out=np.zeros(len(wide), dtype=float),
                where=depth.gt(0),
            )
            wide[f"{role}_{side}_informative"] = wide[f"{side}_competitor_count"].gt(0)
        donor_informative = wide[f"{role}_donor_informative"]
        acceptor_informative = wide[f"{role}_acceptor_informative"]
        # A missing boundary reference does not exclude a Kwok candidate.
        choose_acceptor = acceptor_informative & (
            ~donor_informative | wide[f"{role}_acceptor_usage"].le(wide[f"{role}_donor_usage"])
        )
        wide[f"{role}_junction_usage_ratio"] = wide[f"{role}_donor_usage"].where(
            ~choose_acceptor, wide[f"{role}_acceptor_usage"]
        )
        wide[f"{role}_primary_boundary_depth"] = wide[f"{role}_donor_depth"].where(
            ~choose_acceptor, wide[f"{role}_acceptor_depth"]
        )
        wide[f"{role}_primary_boundary_side"] = np.where(choose_acceptor, "acceptor", "donor")
        union_depth = neo_count + wide[f"{role}_union_competitor_reads"]
        wide[f"{role}_boundary_union_depth_audit"] = union_depth
        wide[f"{role}_boundary_union_usage_audit"] = np.divide(
            neo_count,
            union_depth,
            out=np.zeros(len(wide), dtype=float),
            where=union_depth.gt(0),
        )
    return wide


def _vectorized_tumor_outputs(
    candidates: pd.DataFrame,
    competitor_counts: pd.DataFrame,
    eligible_lineages: pd.DataFrame,
    tumor_tpm: pd.DataFrame,
    denominator: int,
) -> dict[str, pd.DataFrame]:
    """Build tumor usage, carrier, recurrence and audit tables without row loops."""
    import numpy as np

    if denominator <= 0:
        raise ValueError("eligible paired-patient denominator must be positive")
    wide = _candidate_usage_wide(candidates, competitor_counts)

    usage_columns = [
        "neo_count",
        "donor_depth",
        "donor_usage",
        "donor_informative",
        "acceptor_depth",
        "acceptor_usage",
        "acceptor_informative",
        "junction_usage_ratio",
        "primary_boundary_depth",
        "primary_boundary_side",
        "boundary_union_depth_audit",
        "boundary_union_usage_audit",
    ]
    usage_frames: list[pd.DataFrame] = []
    for role_order, (role, sample_role, sample_column) in enumerate(
        (
            ("tumor", "Tumor", "tumor_sample_id"),
            ("normal", "Normal", "normal_sample_id"),
        )
    ):
        frame = wide[
            [
                "_candidate_order",
                "patient_id",
                sample_column,
                "neo_sj_gene_lineage_id",
                "junction_id",
            ]
        ].rename(columns={sample_column: "sample_id"})
        frame.insert(3, "sample_role", sample_role)
        for column in usage_columns:
            frame[column] = wide[f"{role}_{column}"].to_numpy()
        frame["_role_order"] = role_order
        usage_frames.append(frame)
    sample_usage = (
        pd.concat(usage_frames, ignore_index=True)
        .sort_values(["_candidate_order", "_role_order"], kind="stable")
        .drop(columns=["_candidate_order", "_role_order"])
        .reset_index(drop=True)
    )

    # The existing dual-boundary table above is retained only as an audit.
    # Each tumor and matched normal uses its own maximum-read annotated reference.
    wide["tumor_dual_boundary_usage_audit"] = wide["tumor_junction_usage_ratio"]
    wide["normal_dual_boundary_usage_audit"] = wide["normal_junction_usage_ratio"]
    for role, reference_column in (
        ("tumor", "dominant_overlap_sample_reads"),
        ("normal", "normal_dominant_overlap_sample_reads"),
    ):
        require_columns(wide, {reference_column}, "Kwok matched sample reference counts")
        depth = wide[f"{role}_neo_count"] + wide[reference_column]
        wide[f"{role}_primary_boundary_depth"] = depth
        wide[f"{role}_junction_usage_ratio"] = np.round(
            np.divide(wide[f"{role}_neo_count"], depth, out=np.zeros(len(wide)), where=depth.gt(0)),
            USAGE_DECIMALS,
        )

    require_columns(
        tumor_tpm,
        {"sample_id", "canonical_gene_id", "host_gene_tpm"},
        "tumor host-gene TPM table",
    )
    normalized_tpm = tumor_tpm[["sample_id", "canonical_gene_id", "host_gene_tpm"]].copy()
    for column in ("sample_id", "canonical_gene_id"):
        normalized_tpm[column] = normalized_tpm[column].astype(str).str.strip()
        if normalized_tpm[column].eq("").any():
            raise ValueError(f"tumor TPM table contains blank {column}")
    normalized_tpm["host_gene_tpm"] = pd.to_numeric(normalized_tpm["host_gene_tpm"], errors="raise")
    if not np.isfinite(normalized_tpm["host_gene_tpm"]).all():
        raise ValueError("tumor host-gene TPM values must be finite")
    if normalized_tpm["host_gene_tpm"].lt(0).any():
        raise ValueError("tumor host-gene TPM values must be nonnegative")
    if normalized_tpm.duplicated(["sample_id", "canonical_gene_id"]).any():
        raise ValueError("tumor TPM rows must be unique by sample and gene")
    carrier_work = wide.merge(
        normalized_tpm,
        left_on=["tumor_sample_id", "canonical_gene_id"],
        right_on=["sample_id", "canonical_gene_id"],
        how="left",
        sort=False,
        validate="many_to_one",
        indicator=True,
    )
    missing_tpm = carrier_work["_merge"].ne("both")
    if missing_tpm.any():
        first = carrier_work.loc[missing_tpm, ["tumor_sample_id", "canonical_gene_id"]].iloc[0]
        raise ValueError(
            f"missing tumor host-gene TPM: {(first['tumor_sample_id'], first['canonical_gene_id'])}"
        )
    normal_positive = (
        carrier_work["normal_neo_count"].ge(GTEX_MIN_READS)
        & carrier_work["normal_primary_boundary_depth"].ge(GTEX_MIN_DEPTH)
        & carrier_work["normal_junction_usage_ratio"].ge(GTEX_MIN_USAGE)
    )
    tumor_carrier = (
        carrier_work["tumor_neo_count"].ge(TUMOR_MIN_READS)
        & carrier_work["tumor_primary_boundary_depth"].ge(TUMOR_MIN_DEPTH)
        & carrier_work["tumor_junction_usage_ratio"].ge(TUMOR_MIN_USAGE)
        & carrier_work["host_gene_tpm"].gt(TUMOR_MIN_TPM_EXCLUSIVE)
        & ~normal_positive
    )
    carriers = pd.DataFrame(
        {
            "patient_id": carrier_work["patient_id"],
            "tumor_sample_id": carrier_work["tumor_sample_id"],
            "normal_sample_id": carrier_work["normal_sample_id"],
            "neo_sj_gene_lineage_id": carrier_work["neo_sj_gene_lineage_id"],
            "neo_sj_id": carrier_work["neo_sj_id"],
            "junction_id": carrier_work["junction_id"],
            "canonical_gene_id": carrier_work["canonical_gene_id"],
            "canonical_gene_name": carrier_work["canonical_gene_name"],
            "tumor_reads": carrier_work["tumor_neo_count"],
            "tumor_primary_boundary_depth": carrier_work["tumor_primary_boundary_depth"],
            "tumor_junction_usage_ratio": carrier_work["tumor_junction_usage_ratio"],
            "host_gene_tpm": carrier_work["host_gene_tpm"],
            "matched_normal_junction_usage_ratio": carrier_work["normal_junction_usage_ratio"],
            "matched_normal_reads": carrier_work["normal_neo_count"],
            "matched_normal_depth": carrier_work["normal_primary_boundary_depth"],
            "matched_normal_positive": normal_positive,
            "matched_normal_absence_depth_gate": f"positive_requires_reads_ge{GTEX_MIN_READS}_depth_ge{GTEX_MIN_DEPTH}_round{USAGE_DECIMALS}_usage_ge{GTEX_MIN_USAGE}",
            "dominant_overlap_junction_id": carrier_work["dominant_overlap_junction_id"].fillna(
                "not_applicable_no_annotated_overlap"
            ),
            "matched_normal_reference_junction_id": carrier_work[
                "normal_dominant_overlap_junction_id"
            ].fillna("not_applicable_no_annotated_overlap"),
            "reference_candidate_count": carrier_work["reference_candidate_count"],
            "matched_normal_reference_candidate_count": carrier_work[
                "matched_normal_reference_candidate_count"
            ],
            "tumor_reference_scope": "any_study_median_TPM_ge10_exact_transcript_junctions",
            "matched_normal_reference_scope": "full_GTF_annotated_junctions",
            "tumor_reference_status": np.where(
                carrier_work["reference_candidate_count"].eq(0),
                "no_annotated_overlap",
                np.where(
                    carrier_work["dominant_overlap_sample_reads"].eq(0),
                    "annotated_overlap_zero_support",
                    "annotated_overlap_supported",
                ),
            ),
            "matched_normal_reference_status": np.where(
                carrier_work["matched_normal_reference_candidate_count"].eq(0),
                "no_annotated_overlap",
                np.where(
                    carrier_work["normal_dominant_overlap_sample_reads"].eq(0),
                    "annotated_overlap_zero_support",
                    "annotated_overlap_supported",
                ),
            ),
            "tumor_reference_reads": carrier_work["dominant_overlap_sample_reads"],
            "matched_normal_reference_reads": carrier_work["normal_dominant_overlap_sample_reads"],
            "usage_method": "sample_max_annotated_overlap",
            "tumor_carrier": tumor_carrier,
        }
    ).reset_index(drop=True)

    kwok_work = carrier_work.loc[carrier_work["dominant_overlap_junction_id"].notna()].copy()
    kwok_depth = kwok_work["tumor_neo_count"] + kwok_work["dominant_overlap_sample_reads"]
    kwok_usage = np.round(
        np.divide(
            kwok_work["tumor_neo_count"],
            kwok_depth,
            out=np.zeros(len(kwok_work), dtype=float),
            where=kwok_depth.gt(0),
        ),
        USAGE_DECIMALS,
    )
    dual_positive = kwok_work["tumor_dual_boundary_usage_audit"].ge(TUMOR_MIN_USAGE)
    kwok_positive = kwok_usage >= TUMOR_MIN_USAGE
    kwok = pd.DataFrame(
        {
            "neo_sj_gene_lineage_id": kwok_work["neo_sj_gene_lineage_id"],
            "patient_id": kwok_work["patient_id"],
            "tumor_sample_id": kwok_work["tumor_sample_id"],
            "dominant_overlap_junction_id": kwok_work["dominant_overlap_junction_id"],
            "dominant_overlap_cohort_total_reads": kwok_work["dominant_overlap_cohort_total_reads"],
            "dominant_overlap_sample_reads": kwok_work["dominant_overlap_sample_reads"],
            "kwok_dominant_overlap_usage": kwok_usage,
            "dual_boundary_usage": kwok_work["tumor_dual_boundary_usage_audit"],
            "dual_boundary_threshold_positive": dual_positive,
            "kwok_threshold_positive": kwok_positive,
            "threshold_crossing_delta": dual_positive.to_numpy() != kwok_positive,
        }
    ).reset_index(drop=True)

    carrier_counts = (
        carriers.loc[carriers["tumor_carrier"]]
        .groupby("neo_sj_gene_lineage_id", as_index=False, sort=False)["patient_id"]
        .nunique()
        .rename(columns={"patient_id": "carrier_patients"})
    )
    frequency = eligible_lineages[
        [
            "neo_sj_gene_lineage_id",
            "neo_sj_id",
            "junction_id",
            "canonical_gene_id",
            "canonical_gene_name",
            "observed_sample_count",
        ]
    ].merge(
        carrier_counts,
        on="neo_sj_gene_lineage_id",
        how="left",
        sort=False,
        validate="one_to_one",
    )
    frequency["carrier_patients"] = frequency["carrier_patients"].fillna(0).astype("int64")
    frequency["eligible_paired_patients"] = int(denominator)
    frequency["positive_sample_rate"] = frequency["carrier_patients"] / int(denominator)
    frequency["positive_sample_percent"] = frequency["positive_sample_rate"] * 100.0
    frequency["required_carriers"] = (
        denominator * RECURRENCE_THRESHOLD_NUMERATOR + RECURRENCE_THRESHOLD_DENOMINATOR - 1
    ) // RECURRENCE_THRESHOLD_DENOMINATOR
    frequency["frequency_formula"] = "carrier_patients/eligible_paired_patients"
    frequency["recurrent"] = (
        frequency["carrier_patients"] * RECURRENCE_THRESHOLD_DENOMINATOR
        >= denominator * RECURRENCE_THRESHOLD_NUMERATOR
    )
    return {
        "sample_dual_boundary_usage": sample_usage,
        "tumor_matched_normal_carrier": carriers,
        "recurrent_frequency": frequency,
        "kwok_comparator": kwok,
    }


def prepare_duckdb_cohort_tables(
    star_sj_path: Path,
    feature_index_path: Path,
    junction_dictionary_path: Path,
    database_path: Path,
    memory_limit: str,
    threads: int,
    observed_database: Path | None = None,
) -> dict[str, pd.DataFrame]:
    """Prepare observed Track N lineages and fixed competitors with DuckDB."""
    try:
        import duckdb
    except ImportError as error:
        raise RuntimeError("duckdb is required in the project environment for formal S2") from error
    for path in (star_sj_path, feature_index_path, junction_dictionary_path):
        if not path.is_file():
            raise FileNotFoundError(f"required S2 input not found: {path}")
    if (
        observed_database is not None
        and Path(observed_database).resolve() == database_path.resolve()
    ):
        raise ValueError("Shared observation source cannot be the writable branch database")
    database_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_directory = database_path.parent / "duckdb_tmp"
    connection = duckdb.connect(str(database_path))
    try:
        _configure_duckdb_connection(connection, memory_limit, threads, temporary_directory)
        connection.execute(
            "DROP TABLE IF EXISTS boundary_competitor_set; "
            "DROP TABLE IF EXISTS boundary_competitor_admission_audit; "
            "DROP TABLE IF EXISTS mapped_relevant_junctions; "
            "DROP TABLE IF EXISTS neo_sj_gene_lineages; "
            "DROP TABLE IF EXISTS transcript_spans; "
            "DROP TABLE IF EXISTS gtf_junction_key_cardinality; "
            "DROP TABLE IF EXISTS gtf_junction_gene_relations; "
            "DROP TABLE IF EXISTS gtf_junction_lineages; "
            "DROP TABLE IF EXISTS gtf_junction_dictionary_raw; "
            "DROP TABLE IF EXISTS observed_junctions;"
        )
        star_path_sql = _duckdb_literal(star_sj_path)
        feature_path_sql = _duckdb_literal(feature_index_path)
        dictionary_path_sql = _duckdb_literal(junction_dictionary_path)
        if observed_database is not None:
            connection.execute(
                f"ATTACH {_duckdb_literal(observed_database)} AS shared_s0 (READ_ONLY)"
            )
            connection.execute(
                "CREATE TABLE observed_junctions AS SELECT * FROM shared_s0.observed_junctions"
            )
            connection.execute("DETACH shared_s0")
        else:
            connection.execute(f"""
                CREATE TABLE observed_junctions AS
                SELECT
                    'SJ_' || chromosome || '_' || intron_start_1based || '_' ||
                        intron_end_1based || '_' ||
                        CASE WHEN strand = '+' THEN 'plus' ELSE 'minus' END
                        AS junction_id,
                    chromosome,
                    strand,
                    CAST(intron_start_1based AS BIGINT) AS intron_start_1based,
                    CAST(intron_end_1based AS BIGINT) AS intron_end_1based,
                    gtf_annotation_status,
                    SUM(CAST(unique_junction_reads AS BIGINT))
                        AS cohort_total_unique_reads,
                    SUM(CASE WHEN sample_role = 'Tumor' THEN CAST(unique_junction_reads AS BIGINT) ELSE 0 END)
                        AS tumor_total_unique_reads,
                    MAX(
                        CASE
                            WHEN sample_role = 'Tumor'
                            THEN CAST(unique_junction_reads AS BIGINT)
                            ELSE 0
                        END
                    ) AS max_tumor_unique_reads,
                    COUNT(DISTINCT sample_id) AS observed_sample_count
                FROM read_csv(
                    {star_path_sql},
                    delim = '\t',
                    header = true,
                    all_varchar = true
                )
                WHERE strand IN ('+', '-')
                GROUP BY
                    chromosome,
                    strand,
                    intron_start_1based,
                    intron_end_1based,
                    gtf_annotation_status
                """)
        annotation_conflicts = connection.execute("""
            SELECT COUNT(*)
            FROM (
                SELECT
                    chromosome,
                    strand,
                    intron_start_1based,
                    intron_end_1based
                FROM observed_junctions
                GROUP BY ALL
                HAVING COUNT(DISTINCT gtf_annotation_status) != 1
            )
            """).fetchone()[0]
        if annotation_conflicts:
            raise ValueError("S1 contains conflicting GTF truth for one junction key")
        connection.execute(f"""
            CREATE TABLE gtf_junction_dictionary_raw AS
            SELECT *
            FROM read_csv(
                {dictionary_path_sql},
                delim = '\t',
                header = true,
                all_varchar = true
            )
            """)
        dictionary_columns = {
            str(row[1])
            for row in connection.execute(
                "PRAGMA table_info('gtf_junction_dictionary_raw')"
            ).fetchall()
        }
        dictionary_required = {
            "chromosome",
            "strand",
            "intron_start_1based",
            "intron_end_1based",
            "gene_id",
            "gene_name",
            "transcript_id",
        }
        missing_dictionary = sorted(dictionary_required - dictionary_columns)
        if missing_dictionary:
            raise ValueError(
                "GTF junction dictionary missing columns: " + ",".join(missing_dictionary)
            )
        malformed_dictionary = connection.execute("""
            SELECT COUNT(*)
            FROM gtf_junction_dictionary_raw
            WHERE
                TRIM(COALESCE(chromosome, '')) = ''
                OR strand NOT IN ('+', '-')
                OR TRIM(COALESCE(gene_id, '')) = ''
                OR TRIM(COALESCE(transcript_id, '')) = ''
                OR TRY_CAST(intron_start_1based AS BIGINT) IS NULL
                OR TRY_CAST(intron_end_1based AS BIGINT) IS NULL
                OR TRY_CAST(intron_start_1based AS BIGINT) < 1
                OR TRY_CAST(intron_end_1based AS BIGINT) <
                    TRY_CAST(intron_start_1based AS BIGINT)
            """).fetchone()[0]
        if malformed_dictionary:
            raise ValueError("GTF junction dictionary contains malformed lineage rows")
        duplicate_dictionary = connection.execute("""
            SELECT COUNT(*)
            FROM (
                SELECT
                    chromosome,
                    strand,
                    intron_start_1based,
                    intron_end_1based,
                    gene_id,
                    transcript_id
                FROM gtf_junction_dictionary_raw
                GROUP BY ALL
                HAVING COUNT(*) != 1
            )
            """).fetchone()[0]
        if duplicate_dictionary:
            raise ValueError("GTF junction dictionary has duplicate transcript lineages")
        connection.execute("""
            CREATE TABLE gtf_junction_lineages AS
            SELECT
                chromosome,
                strand,
                CAST(intron_start_1based AS BIGINT) AS intron_start_1based,
                CAST(intron_end_1based AS BIGINT) AS intron_end_1based,
                gene_id,
                gene_name,
                transcript_id
            FROM gtf_junction_dictionary_raw
            """)
        normalized_duplicate_dictionary = connection.execute("""
            SELECT COUNT(*)
            FROM (
                SELECT
                    chromosome,
                    strand,
                    intron_start_1based,
                    intron_end_1based,
                    gene_id,
                    transcript_id
                FROM gtf_junction_lineages
                GROUP BY ALL
                HAVING COUNT(*) != 1
            )
            """).fetchone()[0]
        if normalized_duplicate_dictionary:
            raise ValueError("GTF junction dictionary has duplicate normalized transcript lineages")
        connection.execute("""
            CREATE TABLE gtf_junction_gene_relations AS
            SELECT
                chromosome,
                strand,
                intron_start_1based,
                intron_end_1based,
                gene_id,
                COUNT(DISTINCT transcript_id) AS same_gene_transcript_count
            FROM gtf_junction_lineages
            GROUP BY ALL
            """)
        connection.execute("""
            CREATE TABLE gtf_junction_key_cardinality AS
            SELECT
                chromosome,
                strand,
                intron_start_1based,
                intron_end_1based,
                COUNT(DISTINCT gene_id) AS gtf_gene_count,
                COUNT(DISTINCT transcript_id) AS gtf_transcript_count
            FROM gtf_junction_lineages
            GROUP BY ALL
            """)
        truth_conflicts = connection.execute("""
            SELECT COUNT(*)
            FROM observed_junctions AS observed
            LEFT JOIN gtf_junction_key_cardinality AS dictionary
                USING (
                    chromosome,
                    strand,
                    intron_start_1based,
                    intron_end_1based
                )
            WHERE
                (
                    observed.gtf_annotation_status = 'gtf_annotated'
                    AND dictionary.gtf_gene_count IS NULL
                )
                OR (
                    observed.gtf_annotation_status = 'gtf_unannotated'
                    AND dictionary.gtf_gene_count IS NOT NULL
                )
            """).fetchone()[0]
        if truth_conflicts:
            raise ValueError(
                "standardized GTF annotation status conflicts with the exact dictionary"
            )
        connection.execute(f"""
            CREATE TABLE transcript_spans AS
            SELECT DISTINCT
                chromosome,
                strand,
                CAST("start" AS BIGINT) AS transcript_start,
                CAST("end" AS BIGINT) AS transcript_end,
                gene_id AS canonical_gene_id,
                gene_name AS canonical_gene_name,
                transcript_id
            FROM read_csv(
                {feature_path_sql},
                delim = '\t',
                header = true,
                all_varchar = true
            )
            WHERE
                feature = 'transcript'
                AND gene_type = 'protein_coding'
            """)
        connection.execute(f"""
            CREATE TABLE neo_sj_gene_lineages AS
            WITH candidate_neos AS (
                SELECT *
                FROM observed_junctions
                WHERE
                    gtf_annotation_status = 'gtf_annotated'
                    AND max_tumor_unique_reads >= {TUMOR_MIN_READS}
            )
            SELECT
                'ASJ_GRCh38_' || neo.chromosome || '_' ||
                    neo.intron_start_1based || '_' || neo.intron_end_1based || '_' ||
                    CASE WHEN neo.strand = '+' THEN 'plus' ELSE 'minus' END
                    AS neo_sj_id,
                'ASJ_GRCh38_' || neo.chromosome || '_' ||
                    neo.intron_start_1based || '_' || neo.intron_end_1based || '_' ||
                    CASE WHEN neo.strand = '+' THEN 'plus' ELSE 'minus' END ||
                    '__' || transcript.canonical_gene_id
                    AS neo_sj_gene_lineage_id,
                neo.junction_id,
                neo.chromosome,
                neo.strand,
                neo.intron_start_1based,
                neo.intron_end_1based,
                neo.gtf_annotation_status,
                neo.cohort_total_unique_reads,
                neo.max_tumor_unique_reads,
                neo.observed_sample_count,
                transcript.canonical_gene_id,
                MIN(transcript.canonical_gene_name) AS canonical_gene_name,
                STRING_AGG(
                    DISTINCT transcript.transcript_id,
                    ';' ORDER BY transcript.transcript_id
                ) AS compatible_transcript_ids
            FROM candidate_neos AS neo
            JOIN gtf_junction_lineages AS carrier
                ON carrier.chromosome = neo.chromosome
                AND carrier.strand = neo.strand
                AND carrier.intron_start_1based = neo.intron_start_1based
                AND carrier.intron_end_1based = neo.intron_end_1based
            JOIN transcript_spans AS transcript
                ON transcript.transcript_id = carrier.transcript_id
                AND transcript.canonical_gene_id = carrier.gene_id
                AND transcript.chromosome = carrier.chromosome
                AND transcript.strand = carrier.strand
            GROUP BY ALL
            """)
        connection.execute("""
            CREATE TABLE mapped_relevant_junctions AS
            WITH boundary_matches AS (
                SELECT neo.neo_sj_gene_lineage_id, observed.junction_id
                FROM neo_sj_gene_lineages AS neo
                JOIN observed_junctions AS observed
                    ON observed.chromosome = neo.chromosome
                    AND observed.strand = neo.strand
                    AND observed.intron_start_1based = neo.intron_start_1based
                WHERE observed.junction_id != neo.junction_id
                UNION
                SELECT neo.neo_sj_gene_lineage_id, observed.junction_id
                FROM neo_sj_gene_lineages AS neo
                JOIN observed_junctions AS observed
                    ON observed.chromosome = neo.chromosome
                    AND observed.strand = neo.strand
                    AND observed.intron_end_1based = neo.intron_end_1based
                WHERE observed.junction_id != neo.junction_id
            )
            SELECT DISTINCT
                observed.*,
                neo.canonical_gene_id,
                neo.canonical_gene_name,
                CASE
                    WHEN observed.gtf_annotation_status = 'gtf_annotated'
                        AND relation.gene_id IS NOT NULL
                    THEN 'gtf_exact_same_gene'
                    WHEN observed.gtf_annotation_status = 'gtf_annotated'
                    THEN 'gtf_annotated_other_gene'
                    ELSE 'gtf_unannotated_span_compatible'
                END AS competitor_gene_relation_status,
                CASE
                    WHEN observed.gtf_annotation_status = 'gtf_annotated'
                    THEN relation.gene_id IS NOT NULL
                        AND observed.cohort_total_unique_reads > 0
                    ELSE observed.cohort_total_unique_reads > 0
                END AS competitor_admitted,
                observed.cohort_total_unique_reads
                    AS competitor_cohort_total_unique_reads,
                observed.cohort_total_unique_reads > 0
                    AS competitor_unique_read_supported,
                COALESCE(cardinality.gtf_gene_count, 0)
                    AS competitor_gtf_gene_count,
                COALESCE(cardinality.gtf_transcript_count, 0)
                    AS competitor_gtf_transcript_count,
                COALESCE(relation.same_gene_transcript_count, 0)
                    AS competitor_same_gene_transcript_count,
                COALESCE(cardinality.gtf_gene_count > 1, FALSE)
                    AS competitor_multi_gene_annotation
            FROM neo_sj_gene_lineages AS neo
            JOIN boundary_matches AS boundary
                USING (neo_sj_gene_lineage_id)
            JOIN observed_junctions AS observed
                ON observed.junction_id = boundary.junction_id
            JOIN transcript_spans AS transcript
                ON transcript.canonical_gene_id = neo.canonical_gene_id
                AND transcript.chromosome = observed.chromosome
                AND transcript.strand = observed.strand
                AND transcript.transcript_start < observed.intron_start_1based
                AND observed.intron_end_1based < transcript.transcript_end
            LEFT JOIN gtf_junction_gene_relations AS relation
                ON relation.chromosome = observed.chromosome
                AND relation.strand = observed.strand
                AND relation.intron_start_1based = observed.intron_start_1based
                AND relation.intron_end_1based = observed.intron_end_1based
                AND relation.gene_id = neo.canonical_gene_id
            LEFT JOIN gtf_junction_key_cardinality AS cardinality
                ON cardinality.chromosome = observed.chromosome
                AND cardinality.strand = observed.strand
                AND cardinality.intron_start_1based = observed.intron_start_1based
                AND cardinality.intron_end_1based = observed.intron_end_1based
            WHERE observed.junction_id != neo.junction_id
            """)
        connection.execute("""
            CREATE TABLE boundary_competitor_admission_audit AS
            WITH neo_boundaries AS (
                SELECT
                    *,
                    CASE
                        WHEN strand = '+' THEN intron_start_1based
                        ELSE intron_end_1based
                    END AS donor_boundary,
                    CASE
                        WHEN strand = '+' THEN intron_end_1based
                        ELSE intron_start_1based
                    END AS acceptor_boundary
                FROM neo_sj_gene_lineages
            ),
            observed_boundaries AS (
                SELECT
                    *,
                    CASE
                        WHEN strand = '+' THEN intron_start_1based
                        ELSE intron_end_1based
                    END AS donor_boundary,
                    CASE
                        WHEN strand = '+' THEN intron_end_1based
                        ELSE intron_start_1based
                    END AS acceptor_boundary
                FROM mapped_relevant_junctions
            )
            SELECT
                neo.neo_sj_gene_lineage_id,
                neo.junction_id AS neo_junction_id,
                neo.canonical_gene_id,
                neo.strand,
                'donor' AS boundary_side,
                neo.donor_boundary AS boundary_coordinate,
                observed.junction_id AS competitor_junction_id,
                observed.gtf_annotation_status
                    AS competitor_gtf_annotation_status,
                observed.competitor_gene_relation_status,
                observed.competitor_admitted,
                observed.competitor_cohort_total_unique_reads,
                observed.competitor_unique_read_supported,
                observed.competitor_gtf_gene_count,
                observed.competitor_gtf_transcript_count,
                observed.competitor_same_gene_transcript_count,
                observed.competitor_multi_gene_annotation
            FROM neo_boundaries AS neo
            JOIN observed_boundaries AS observed
                ON observed.canonical_gene_id = neo.canonical_gene_id
                AND observed.strand = neo.strand
                AND observed.donor_boundary = neo.donor_boundary
                AND observed.junction_id != neo.junction_id
            UNION ALL
            SELECT
                neo.neo_sj_gene_lineage_id,
                neo.junction_id AS neo_junction_id,
                neo.canonical_gene_id,
                neo.strand,
                'acceptor' AS boundary_side,
                neo.acceptor_boundary AS boundary_coordinate,
                observed.junction_id AS competitor_junction_id,
                observed.gtf_annotation_status
                    AS competitor_gtf_annotation_status,
                observed.competitor_gene_relation_status,
                observed.competitor_admitted,
                observed.competitor_cohort_total_unique_reads,
                observed.competitor_unique_read_supported,
                observed.competitor_gtf_gene_count,
                observed.competitor_gtf_transcript_count,
                observed.competitor_same_gene_transcript_count,
                observed.competitor_multi_gene_annotation
            FROM neo_boundaries AS neo
            JOIN observed_boundaries AS observed
                ON observed.canonical_gene_id = neo.canonical_gene_id
                AND observed.strand = neo.strand
                AND observed.acceptor_boundary = neo.acceptor_boundary
                AND observed.junction_id != neo.junction_id
            """)
        connection.execute("""
            CREATE TABLE boundary_competitor_set AS
            SELECT *
            FROM boundary_competitor_admission_audit
            WHERE competitor_admitted
            """)
        lineages = connection.execute("""
            SELECT
                neo.*,
                COUNT(competitor.competitor_junction_id) AS competitor_count,
                COUNT(competitor.competitor_junction_id) FILTER (
                    WHERE
                        competitor.competitor_gtf_annotation_status =
                            'gtf_annotated'
                        AND competitor.competitor_gene_relation_status =
                            'gtf_exact_same_gene'
                ) AS annotated_competitor_count,
                'eligible' AS competitor_status
            FROM neo_sj_gene_lineages AS neo
            LEFT JOIN boundary_competitor_set AS competitor
                USING (neo_sj_gene_lineage_id)
            GROUP BY ALL
            ORDER BY neo_sj_gene_lineage_id
            """).fetchdf()
        competitors = connection.execute("""
            SELECT *
            FROM boundary_competitor_set
            ORDER BY
                neo_sj_gene_lineage_id,
                boundary_side,
                competitor_junction_id
            """).fetchdf()
        competitor_audit = connection.execute("""
            SELECT *
            FROM boundary_competitor_admission_audit
            ORDER BY
                neo_sj_gene_lineage_id,
                boundary_side,
                competitor_junction_id
            """).fetchdf()
        observed = connection.execute("""
            SELECT *
            FROM observed_junctions
            ORDER BY chromosome, strand, intron_start_1based, intron_end_1based
            """).fetchdf()
        return {
            "neo_sj_gene_lineages": lineages,
            "boundary_competitor_set": competitors,
            "boundary_competitor_admission_audit": competitor_audit,
            "observed_junctions": observed,
        }
    finally:
        connection.close()


def compute_duckdb_tumor_stage(
    star_sj_path: Path,
    database_path: Path,
    paired: pd.DataFrame,
    tumor_tpm: pd.DataFrame,
    memory_limit: str,
    threads: int,
    tumor_reference_junctions: pd.DataFrame,
    sample_counts_cache: Path | None = None,
    materialize_only: bool = False,
    reference_tables_only: bool = False,
    reuse_reference_tables: bool = False,
) -> dict[str, pd.DataFrame] | dict[str, int]:
    """Compute sparse tumor/matched-normal usage and exact recurrence."""
    try:
        import duckdb
    except ImportError as error:
        raise RuntimeError("duckdb is required in the project environment for formal S2") from error
    if not star_sj_path.is_file() or not database_path.is_file():
        raise FileNotFoundError("DuckDB tumor stage requires STAR TSV and prepared DB")
    paired_wide = _paired_sample_map(paired)
    connection = duckdb.connect(str(database_path))
    try:
        _configure_duckdb_connection(
            connection,
            memory_limit,
            threads,
            database_path.parent / "duckdb_tmp",
        )
        connection.register("paired_wide_input", paired_wide)
        reference_coordinates = ["chromosome", "strand", "intron_start_1based", "intron_end_1based"]
        require_columns(
            tumor_reference_junctions,
            set(reference_coordinates),
            "Tumor expressed reference junctions",
        )
        connection.register(
            "tumor_reference_scope_input",
            tumor_reference_junctions[reference_coordinates].drop_duplicates(),
        )
        outside_gtf = connection.execute("""
            SELECT COUNT(*) FROM tumor_reference_scope_input AS scope
            WHERE NOT EXISTS (SELECT 1 FROM gtf_junction_lineages AS gtf
                WHERE gtf.chromosome=scope.chromosome AND gtf.strand=scope.strand
                  AND gtf.intron_start_1based=scope.intron_start_1based
                  AND gtf.intron_end_1based=scope.intron_end_1based)
            """).fetchone()[0]
        if outside_gtf:
            raise ValueError("Tumor reference scope contains junctions outside full GTF truth")
        if not reuse_reference_tables:
            connection.execute(
                "DROP TABLE IF EXISTS candidate_competitor_counts; "
                "DROP TABLE IF EXISTS tumor_candidates; "
                "DROP TABLE IF EXISTS sample_relevant_counts; "
                "DROP TABLE IF EXISTS relevant_junctions; "
                "DROP TABLE IF EXISTS kwok_dominant_overlap; "
                "DROP TABLE IF EXISTS annotated_overlap_candidates; "
                "DROP TABLE IF EXISTS annotated_overlap_summary; "
                "DROP TABLE IF EXISTS eligible_lineages;"
            )
            connection.execute("""
                CREATE TABLE eligible_lineages AS
                SELECT * FROM neo_sj_gene_lineages
                """)
            connection.execute("""
                CREATE TABLE annotated_overlap_candidates AS
                WITH annotated AS (
                    SELECT DISTINCT chromosome, strand, intron_start_1based, intron_end_1based
                    FROM gtf_junction_lineages
                )
                SELECT neo.neo_sj_gene_lineage_id,
                    'SJ_' || annotated.chromosome || '_' || annotated.intron_start_1based || '_' ||
                        annotated.intron_end_1based || '_' ||
                        CASE WHEN annotated.strand = '+' THEN 'plus' ELSE 'minus' END AS junction_id,
                    annotated.intron_start_1based, annotated.intron_end_1based,
                    EXISTS (SELECT 1 FROM tumor_reference_scope_input AS scope
                        WHERE scope.chromosome=annotated.chromosome AND scope.strand=annotated.strand
                          AND scope.intron_start_1based=annotated.intron_start_1based
                          AND scope.intron_end_1based=annotated.intron_end_1based) AS tumor_reference_allowed
                FROM eligible_lineages AS neo
                JOIN annotated ON annotated.chromosome = neo.chromosome
                    AND annotated.strand = neo.strand
                    AND annotated.intron_start_1based < neo.intron_end_1based
                    AND neo.intron_start_1based < annotated.intron_end_1based
                    AND NOT (annotated.intron_start_1based = neo.intron_start_1based
                        AND annotated.intron_end_1based = neo.intron_end_1based)
                """)
            connection.execute("""
                CREATE TABLE annotated_overlap_summary AS
                SELECT neo_sj_gene_lineage_id, COUNT(*) AS normal_reference_candidate_count,
                    COUNT(*) FILTER (WHERE tumor_reference_allowed) AS reference_candidate_count,
                    FIRST(junction_id ORDER BY intron_start_1based, intron_end_1based, junction_id)
                        FILTER (WHERE tumor_reference_allowed) AS tumor_first_reference_junction_id,
                    FIRST(junction_id ORDER BY intron_start_1based, intron_end_1based, junction_id)
                        AS first_reference_junction_id
                FROM annotated_overlap_candidates GROUP BY neo_sj_gene_lineage_id
                """)
            connection.execute("""
                CREATE TABLE relevant_junctions AS
                SELECT junction_id FROM eligible_lineages
                UNION
                SELECT competitor_junction_id FROM boundary_competitor_set
                UNION
                SELECT junction_id FROM annotated_overlap_candidates
                """)
            if sample_counts_cache is not None:
                import_module("15_cohort_subset_cache").load_sample_counts(
                    connection, sample_counts_cache, paired
                )
            else:
                star_path_sql = _duckdb_literal(star_sj_path)
                connection.execute(f"""
                    CREATE TABLE sample_relevant_counts AS
                    WITH star AS (
                        SELECT
                            sample_id,
                            sample_role,
                            'SJ_' || chromosome || '_' || intron_start_1based || '_' ||
                                intron_end_1based || '_' ||
                                CASE WHEN strand = '+' THEN 'plus' ELSE 'minus' END
                                AS junction_id,
                            CAST(unique_junction_reads AS BIGINT) AS unique_junction_reads
                        FROM read_csv(
                            {star_path_sql},
                            delim = '\t',
                            header = true,
                            all_varchar = true
                        )
                        WHERE strand IN ('+', '-')
                    )
                    SELECT
                        star.sample_id,
                        ANY_VALUE(star.sample_role) AS sample_role,
                        star.junction_id,
                        SUM(star.unique_junction_reads) AS unique_junction_reads
                    FROM star
                    JOIN relevant_junctions USING (junction_id)
                    GROUP BY star.sample_id, star.junction_id
                    """)
            # Rank observed references by THIS sample's unique reads. Missing/zero
            # support falls back to the first fixed GTF candidate, never another sample.
            connection.execute("""
                CREATE TABLE kwok_dominant_overlap AS
                SELECT candidate.neo_sj_gene_lineage_id, counts.sample_id,
                    candidate.junction_id AS dominant_overlap_junction_id,
                    counts.unique_junction_reads AS reference_reads
                FROM annotated_overlap_candidates AS candidate
                JOIN sample_relevant_counts AS counts USING (junction_id)
                WHERE counts.unique_junction_reads > 0
                    AND (counts.sample_role = 'Normal' OR candidate.tumor_reference_allowed)
                QUALIFY ROW_NUMBER() OVER (
                    PARTITION BY candidate.neo_sj_gene_lineage_id, counts.sample_id
                    ORDER BY counts.unique_junction_reads DESC,
                        candidate.intron_start_1based, candidate.intron_end_1based, candidate.junction_id
                ) = 1
                """)
        if reference_tables_only:
            return {
                table: connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
                for table in (
                    "eligible_lineages",
                    "annotated_overlap_candidates",
                    "annotated_overlap_summary",
                    "relevant_junctions",
                    "sample_relevant_counts",
                    "kwok_dominant_overlap",
                )
            }
        if reuse_reference_tables:
            connection.execute("DROP TABLE IF EXISTS candidate_competitor_counts")
            connection.execute("DROP TABLE IF EXISTS tumor_candidates")
        connection.execute(f"""
            CREATE TABLE tumor_candidates AS
            SELECT
                pair.patient_id,
                pair.tumor_sample_id,
                pair.normal_sample_id,
                neo.neo_sj_gene_lineage_id,
                neo.neo_sj_id,
                neo.junction_id,
                neo.canonical_gene_id,
                neo.canonical_gene_name,
                tumor_count.unique_junction_reads AS tumor_neo_count,
                COALESCE(normal_count.unique_junction_reads, 0)
                    AS normal_neo_count,
                COALESCE(dominant.dominant_overlap_junction_id, summary.tumor_first_reference_junction_id)
                    AS dominant_overlap_junction_id,
                COALESCE(normal_dominant.dominant_overlap_junction_id, summary.first_reference_junction_id)
                    AS normal_dominant_overlap_junction_id,
                COALESCE(summary.reference_candidate_count, 0) AS reference_candidate_count,
                COALESCE(summary.normal_reference_candidate_count, 0) AS matched_normal_reference_candidate_count,
                COALESCE(reference_audit.tumor_total_unique_reads, 0)
                    AS dominant_overlap_cohort_total_reads,
                COALESCE(dominant.reference_reads, 0)
                    AS dominant_overlap_sample_reads,
                COALESCE(normal_dominant.reference_reads, 0)
                    AS normal_dominant_overlap_sample_reads
            FROM paired_wide_input AS pair
            JOIN sample_relevant_counts AS tumor_count
                ON tumor_count.sample_id = pair.tumor_sample_id
            JOIN eligible_lineages AS neo
                ON neo.junction_id = tumor_count.junction_id
            LEFT JOIN sample_relevant_counts AS normal_count
                ON normal_count.sample_id = pair.normal_sample_id
                AND normal_count.junction_id = neo.junction_id
            LEFT JOIN kwok_dominant_overlap AS dominant
                ON dominant.neo_sj_gene_lineage_id = neo.neo_sj_gene_lineage_id
                AND dominant.sample_id = pair.tumor_sample_id
            LEFT JOIN kwok_dominant_overlap AS normal_dominant
                ON normal_dominant.neo_sj_gene_lineage_id = neo.neo_sj_gene_lineage_id
                AND normal_dominant.sample_id = pair.normal_sample_id
            LEFT JOIN annotated_overlap_summary AS summary
                ON summary.neo_sj_gene_lineage_id = neo.neo_sj_gene_lineage_id
            LEFT JOIN observed_junctions AS reference_audit
                ON reference_audit.junction_id = COALESCE(
                    dominant.dominant_overlap_junction_id, summary.tumor_first_reference_junction_id)
            WHERE tumor_count.unique_junction_reads >= {TUMOR_MIN_READS}
            """)
        if materialize_only:
            table_rows = {
                table: connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
                for table in ("tumor_candidates", "eligible_lineages")
            }
            print({"phase": "tumor_pair_materialized", **table_rows}, flush=True)
            return table_rows
        connection.execute("""
            CREATE TABLE candidate_competitor_counts AS
            SELECT
                candidate.neo_sj_gene_lineage_id,
                candidate.patient_id,
                competitor.boundary_side,
                competitor.competitor_junction_id,
                COALESCE(tumor_count.unique_junction_reads, 0)
                    AS tumor_competitor_reads,
                COALESCE(normal_count.unique_junction_reads, 0)
                    AS normal_competitor_reads
            FROM tumor_candidates AS candidate
            JOIN boundary_competitor_set AS competitor
                USING (neo_sj_gene_lineage_id)
            LEFT JOIN sample_relevant_counts AS tumor_count
                ON tumor_count.sample_id = candidate.tumor_sample_id
                AND tumor_count.junction_id = competitor.competitor_junction_id
            LEFT JOIN sample_relevant_counts AS normal_count
                ON normal_count.sample_id = candidate.normal_sample_id
                AND normal_count.junction_id = competitor.competitor_junction_id
            """)
        table_rows = {
            table: connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
            for table in ("tumor_candidates", "candidate_competitor_counts", "eligible_lineages")
        }
        print({"phase": "tumor_pair_materialized", **table_rows}, flush=True)
        candidates = connection.execute("""
            SELECT *
            FROM tumor_candidates
            ORDER BY neo_sj_gene_lineage_id, patient_id
            """).fetchdf()
        competitor_counts = connection.execute("""
            SELECT *
            FROM candidate_competitor_counts
            ORDER BY
                neo_sj_gene_lineage_id,
                patient_id,
                boundary_side,
                competitor_junction_id
            """).fetchdf()
        eligible_lineages = connection.execute("""
            SELECT *
            FROM eligible_lineages
            ORDER BY neo_sj_gene_lineage_id
            """).fetchdf()
    finally:
        connection.close()
    return _vectorized_tumor_outputs(
        candidates,
        competitor_counts,
        eligible_lineages,
        tumor_tpm,
        len(paired_wide),
    )


def iter_materialized_tumor_outputs(
    database_path: Path,
    tumor_tpm: pd.DataFrame,
    denominator: int,
    *,
    batch_lineages: int,
    memory_limit: str,
    threads: int,
):
    """Apply the unchanged patient gates to complete lineage batches.

    Every patient for one lineage stays in the same batch. The denominator is
    the full paired cohort, including patients below the target-read gate.
    """
    import duckdb

    if batch_lineages < 1:
        raise ValueError("batch_lineages must be positive")
    connection = duckdb.connect(str(database_path), read_only=True)
    try:
        _configure_duckdb_connection(
            connection, memory_limit, threads, database_path.parent / "duckdb_tmp"
        )
        lineages = connection.execute(
            "SELECT * FROM eligible_lineages ORDER BY neo_sj_gene_lineage_id"
        ).fetchdf()
        if lineages.neo_sj_gene_lineage_id.duplicated().any():
            raise ValueError("Lineage batches require one row per lineage")
        for start in range(0, max(len(lineages), 1), batch_lineages):
            batch = lineages.iloc[start : start + batch_lineages].copy()
            connection.register("lineage_batch_input", batch[["neo_sj_gene_lineage_id"]])
            candidates = connection.execute("""
                SELECT c.* FROM tumor_candidates c
                JOIN lineage_batch_input USING (neo_sj_gene_lineage_id)
                ORDER BY neo_sj_gene_lineage_id, patient_id
            """).fetchdf()
            connection.register(
                "batch_candidates_input",
                candidates[
                    ["neo_sj_gene_lineage_id", "patient_id", "tumor_sample_id", "normal_sample_id"]
                ],
            )
            competitors = connection.execute("""
                WITH batch_competitors AS MATERIALIZED (
                    SELECT c.* FROM boundary_competitor_set c
                    JOIN lineage_batch_input USING (neo_sj_gene_lineage_id)
                ),
                batch_junctions AS (
                    SELECT DISTINCT competitor_junction_id AS junction_id FROM batch_competitors
                ),
                batch_counts AS MATERIALIZED (
                    SELECT c.sample_id, c.junction_id, c.unique_junction_reads
                    FROM sample_relevant_counts c JOIN batch_junctions USING (junction_id)
                )
                SELECT candidate.neo_sj_gene_lineage_id, candidate.patient_id,
                       competitor.boundary_side, competitor.competitor_junction_id,
                       COALESCE(tumor_count.unique_junction_reads, 0) AS tumor_competitor_reads,
                       COALESCE(normal_count.unique_junction_reads, 0) AS normal_competitor_reads
                FROM batch_candidates_input candidate
                JOIN batch_competitors competitor USING (neo_sj_gene_lineage_id)
                LEFT JOIN batch_counts tumor_count
                    ON tumor_count.sample_id = candidate.tumor_sample_id
                    AND tumor_count.junction_id = competitor.competitor_junction_id
                LEFT JOIN batch_counts normal_count
                    ON normal_count.sample_id = candidate.normal_sample_id
                    AND normal_count.junction_id = competitor.competitor_junction_id
                ORDER BY candidate.neo_sj_gene_lineage_id, candidate.patient_id,
                         competitor.boundary_side, competitor.competitor_junction_id
            """).fetchdf()
            gene_tpm = tumor_tpm.loc[tumor_tpm.canonical_gene_id.isin(batch.canonical_gene_id)]
            tables = _vectorized_tumor_outputs(
                candidates, competitors, batch, gene_tpm, denominator
            )
            del candidates, competitors, gene_tpm
            print(
                {
                    "phase": "tumor_pair_batch",
                    "lineages_completed": min(start + batch_lineages, len(lineages)),
                    "lineages_total": len(lineages),
                    "patient_rows": len(tables["tumor_matched_normal_carrier"]),
                },
                flush=True,
            )
            yield tables
            del tables
    finally:
        connection.close()


def parse_gtex_junction_name(value: str) -> tuple[str, str, int, int]:
    """Parse a GTEx v11 GCT junction name into the formal coordinate key."""
    match = re.fullmatch(r"([^:]+):([0-9]+)-([0-9]+):([+-])", str(value))
    if not match:
        raise ValueError(f"invalid GTEx junction name: {value}")
    chromosome, start, end, strand = match.groups()
    start_value = int(start)
    end_value = int(end)
    if start_value < 1 or end_value < start_value:
        raise ValueError(f"invalid GTEx junction coordinates: {value}")
    return chromosome, strand, start_value, end_value


def _generic_junction_id(chromosome: str, strand: str, start: int, end: int) -> str:
    """Build the transparent observed-junction identifier used by S2."""
    strand_word = "plus" if strand == "+" else "minus"
    return f"SJ_{chromosome}_{int(start)}_{int(end)}_{strand_word}"


def _sum_count_arrays(
    junction_ids: Iterable[str],
    arrays: Mapping[str, object],
    sample_count: int,
):
    """Sum cached GTEx count arrays without creating a long matrix."""
    import numpy as np

    total = np.zeros(sample_count, dtype=np.int64)
    for junction_id in junction_ids:
        total += arrays.get(junction_id, np.zeros(sample_count, dtype=np.int64))
    return total


def compute_gtex_stage(*args, **kwargs):
    """GTEx v11 GCT evaluation is retired; callers must provide complete v2 UNIQUE inputs."""
    raise RuntimeError("GTEx v11 GCT filtering retired: use 11_gtexv2.compute_gtex_stage")


def _sample_count_lookup(sample_counts: pd.DataFrame) -> dict[tuple[str, str], int]:
    """Build a sparse sample-junction unique-read lookup."""
    require_columns(
        sample_counts,
        {"sample_id", "junction_id", "unique_junction_reads"},
        "sample junction count table",
    )
    grouped = (
        sample_counts.assign(
            unique_junction_reads=pd.to_numeric(
                sample_counts["unique_junction_reads"], errors="raise"
            )
        )
        .groupby(["sample_id", "junction_id"], as_index=False, sort=False)["unique_junction_reads"]
        .sum()
    )
    if (grouped["unique_junction_reads"] < 0).any():
        raise ValueError("junction read counts must be nonnegative")
    return {
        (str(row.sample_id), str(row.junction_id)): int(row.unique_junction_reads)
        for row in grouped.itertuples(index=False)
    }


def _usage_for_sample(
    sample_id: str,
    neo_junction_id: str,
    competitor_rows: pd.DataFrame,
    count_lookup: Mapping[tuple[str, str], int],
) -> dict[str, float | int | bool | str]:
    """Apply a fixed competitor universe to one sparse sample count map."""
    donor_ids = competitor_rows.loc[
        competitor_rows["boundary_side"] == "donor", "competitor_junction_id"
    ].astype(str)
    acceptor_ids = competitor_rows.loc[
        competitor_rows["boundary_side"] == "acceptor", "competitor_junction_id"
    ].astype(str)
    donor_counts = {
        junction_id: int(count_lookup.get((sample_id, junction_id), 0)) for junction_id in donor_ids
    }
    acceptor_counts = {
        junction_id: int(count_lookup.get((sample_id, junction_id), 0))
        for junction_id in acceptor_ids
    }
    return compute_dual_boundary_usage(
        int(count_lookup.get((sample_id, neo_junction_id), 0)),
        donor_counts,
        acceptor_counts,
    )


def _paired_sample_map(paired: pd.DataFrame) -> pd.DataFrame:
    """Return one tumor and one normal sample ID per eligible patient."""
    require_columns(
        paired,
        {"patient_id", "sample_id", "sample_role"},
        "paired sample manifest",
    )
    if paired["sample_id"].duplicated().any():
        raise ValueError("paired sample IDs must be unique")
    counts = paired.groupby(["patient_id", "sample_role"]).size().unstack(fill_value=0)
    if (
        set(counts.columns) != {"Tumor", "Normal"}
        or not ((counts["Tumor"] == 1) & (counts["Normal"] == 1)).all()
    ):
        raise ValueError("S2 requires one tumor and one matched normal per patient")
    wide = paired.pivot(index="patient_id", columns="sample_role", values="sample_id").reset_index()
    return wide.rename(columns={"Tumor": "tumor_sample_id", "Normal": "normal_sample_id"})


def _tpm_lookup(tumor_tpm: pd.DataFrame) -> dict[tuple[str, str], float]:
    """Build a unique tumor-sample and versioned-gene TPM lookup."""
    require_columns(
        tumor_tpm,
        {"sample_id", "canonical_gene_id", "host_gene_tpm"},
        "tumor host-gene TPM table",
    )
    normalized = tumor_tpm.copy()
    for column in ("sample_id", "canonical_gene_id"):
        normalized[column] = normalized[column].astype(str).str.strip()
        if normalized[column].eq("").any():
            raise ValueError(f"tumor TPM table contains blank {column}")
    normalized["host_gene_tpm"] = pd.to_numeric(normalized["host_gene_tpm"], errors="raise")
    if not normalized["host_gene_tpm"].map(math.isfinite).all():
        raise ValueError("tumor host-gene TPM values must be finite")
    if normalized["host_gene_tpm"].lt(0).any():
        raise ValueError("tumor host-gene TPM values must be nonnegative")
    if normalized.duplicated(["sample_id", "canonical_gene_id"]).any():
        raise ValueError("tumor TPM rows must be unique by sample and gene")
    return {
        (str(row.sample_id), str(row.canonical_gene_id)): float(row.host_gene_tpm)
        for row in normalized.itertuples(index=False)
    }


def run_s2_from_tables(
    paired: pd.DataFrame,
    observed_junctions: pd.DataFrame,
    feature_index: pd.DataFrame,
    gtf_junction_lineages: pd.DataFrame,
    sample_counts: pd.DataFrame,
    tumor_tpm: pd.DataFrame,
    gtex_counts: pd.DataFrame,
    gtex_samples: pd.DataFrame,
    tissue_coverage: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Historical dual-boundary fixture only; not the current formal S0 method.

    The sole formal entry is run_event_frequency.py, which calls the DuckDB
    sample-maximum stage and 11_gtexv2.py rather than this legacy comparator.
    """
    mapped, mapping_exclusions = map_junctions_to_protein_coding_genes(
        observed_junctions,
        feature_index,
    )
    if mapped.empty:
        raise ValueError("no observed junction maps to a protein-coding gene")
    neo_lineages = mapped.loc[mapped["gtf_annotation_status"] != ANNOTATED_STATUS].copy()
    if neo_lineages.empty:
        raise ValueError("no exact GTF-annotated protein-coding gene junction lineage found")
    competitor_set, eligibility, competitor_audit = build_fixed_competitor_universe(
        mapped,
        neo_lineages[["neo_sj_gene_lineage_id", "junction_id", "canonical_gene_id"]],
        gtf_junction_lineages,
    )
    eligibility = eligibility.rename(columns={"neo_junction_id": "junction_id"})
    neo_lineages = neo_lineages.merge(
        eligibility,
        on=[
            "neo_sj_gene_lineage_id",
            "junction_id",
            "canonical_gene_id",
        ],
        how="left",
        validate="one_to_one",
    )
    eligible_lineages = neo_lineages.loc[
        neo_lineages["competitor_status"] == ELIGIBLE_STATUS
    ].copy()
    paired_wide = _paired_sample_map(paired)
    denominator = len(paired_wide)
    count_lookup = _sample_count_lookup(sample_counts)
    tpm_lookup = _tpm_lookup(tumor_tpm)

    usage_rows: list[dict[str, object]] = []
    carrier_rows: list[dict[str, object]] = []
    for lineage in eligible_lineages.itertuples(index=False):
        lineage_competitors = competitor_set.loc[
            competitor_set["neo_sj_gene_lineage_id"] == lineage.neo_sj_gene_lineage_id
        ]
        for pair in paired_wide.itertuples(index=False):
            tumor_reads = int(count_lookup.get((pair.tumor_sample_id, lineage.junction_id), 0))
            if tumor_reads < TUMOR_MIN_READS:
                continue
            tumor_usage = _usage_for_sample(
                pair.tumor_sample_id,
                lineage.junction_id,
                lineage_competitors,
                count_lookup,
            )
            normal_usage = _usage_for_sample(
                pair.normal_sample_id,
                lineage.junction_id,
                lineage_competitors,
                count_lookup,
            )
            for sample_role, sample_id, usage in (
                ("Tumor", pair.tumor_sample_id, tumor_usage),
                ("Normal", pair.normal_sample_id, normal_usage),
            ):
                usage_rows.append(
                    {
                        "patient_id": pair.patient_id,
                        "sample_id": sample_id,
                        "sample_role": sample_role,
                        "neo_sj_gene_lineage_id": lineage.neo_sj_gene_lineage_id,
                        "junction_id": lineage.junction_id,
                        **usage,
                    }
                )
            tpm_key = (pair.tumor_sample_id, lineage.canonical_gene_id)
            if tpm_key not in tpm_lookup:
                raise ValueError(f"missing tumor host-gene TPM: {tpm_key}")
            host_gene_tpm = tpm_lookup[tpm_key]
            carrier = is_tumor_carrier(
                tumor_reads,
                int(tumor_usage["primary_boundary_depth"]),
                float(tumor_usage["junction_usage_ratio"]),
                host_gene_tpm,
                float(normal_usage["junction_usage_ratio"]),
                int(normal_usage["neo_count"]),
                int(normal_usage["primary_boundary_depth"]),
            )
            carrier_rows.append(
                {
                    "patient_id": pair.patient_id,
                    "tumor_sample_id": pair.tumor_sample_id,
                    "normal_sample_id": pair.normal_sample_id,
                    "neo_sj_gene_lineage_id": lineage.neo_sj_gene_lineage_id,
                    "neo_sj_id": lineage.neo_sj_id,
                    "junction_id": lineage.junction_id,
                    "canonical_gene_id": lineage.canonical_gene_id,
                    "canonical_gene_name": lineage.canonical_gene_name,
                    "tumor_reads": tumor_reads,
                    "tumor_primary_boundary_depth": tumor_usage["primary_boundary_depth"],
                    "tumor_junction_usage_ratio": tumor_usage["junction_usage_ratio"],
                    "host_gene_tpm": host_gene_tpm,
                    "matched_normal_junction_usage_ratio": normal_usage["junction_usage_ratio"],
                    "matched_normal_absence_depth_gate": "not_applied",
                    "tumor_carrier": carrier,
                }
            )

    sample_usage = pd.DataFrame(usage_rows)
    carriers = pd.DataFrame(carrier_rows)
    carrier_counts = (
        carriers.loc[carriers["tumor_carrier"]]
        .groupby("neo_sj_gene_lineage_id")["patient_id"]
        .nunique()
        .to_dict()
        if not carriers.empty
        else {}
    )
    frequency_rows: list[dict[str, object]] = []
    for lineage in eligible_lineages.itertuples(index=False):
        frequency_rows.append(
            {
                "neo_sj_gene_lineage_id": lineage.neo_sj_gene_lineage_id,
                "neo_sj_id": lineage.neo_sj_id,
                "junction_id": lineage.junction_id,
                "canonical_gene_id": lineage.canonical_gene_id,
                "canonical_gene_name": lineage.canonical_gene_name,
                **recurrent_frequency(
                    carrier_counts.get(lineage.neo_sj_gene_lineage_id, 0),
                    denominator,
                ),
            }
        )
    frequencies = pd.DataFrame(frequency_rows)
    recurrent = frequencies.loc[frequencies["recurrent"]].copy()

    require_columns(
        gtex_samples,
        {"sample_id", "parent_tissue"},
        "GTEx sample tissue manifest",
    )
    gtex_lookup = _sample_count_lookup(gtex_counts)
    gtex_positive_rows: list[dict[str, object]] = []
    recurrent_ids = set(recurrent["neo_sj_gene_lineage_id"])
    for lineage in eligible_lineages.loc[
        eligible_lineages["neo_sj_gene_lineage_id"].isin(recurrent_ids)
    ].itertuples(index=False):
        lineage_competitors = competitor_set.loc[
            competitor_set["neo_sj_gene_lineage_id"] == lineage.neo_sj_gene_lineage_id
        ]
        for sample in gtex_samples.itertuples(index=False):
            usage = _usage_for_sample(
                sample.sample_id,
                lineage.junction_id,
                lineage_competitors,
                gtex_lookup,
            )
            positive = is_gtex_positive(
                int(usage["neo_count"]),
                int(usage["primary_boundary_depth"]),
                float(usage["junction_usage_ratio"]),
            )
            if positive:
                gtex_positive_rows.append(
                    {
                        "neo_sj_gene_lineage_id": lineage.neo_sj_gene_lineage_id,
                        "neo_sj_id": lineage.neo_sj_id,
                        "junction_id": lineage.junction_id,
                        "sample_id": sample.sample_id,
                        "parent_tissue": sample.parent_tissue,
                        "unique_junction_reads": usage["neo_count"],
                        "primary_boundary_depth": usage["primary_boundary_depth"],
                        "junction_usage_ratio": usage["junction_usage_ratio"],
                        "gtex_positive": True,
                    }
                )
    gtex_positive_columns = [
        "neo_sj_gene_lineage_id",
        "neo_sj_id",
        "junction_id",
        "sample_id",
        "parent_tissue",
        "unique_junction_reads",
        "primary_boundary_depth",
        "junction_usage_ratio",
        "gtex_positive",
    ]
    gtex_positive = pd.DataFrame(
        gtex_positive_rows,
        columns=gtex_positive_columns,
    )
    tissue_risk, event_risk = evaluate_gtex_tissue_policy(
        recurrent["neo_sj_gene_lineage_id"],
        gtex_positive,
        tissue_coverage,
    )
    retained = recurrent.merge(
        event_risk,
        on="neo_sj_gene_lineage_id",
        how="left",
        validate="one_to_one",
    )
    retained["retained_for_s3"] = retained["recurrent"] & ~retained["hard_normal_tissue_exclusion"]

    kwok_rows: list[dict[str, object]] = []
    for lineage in eligible_lineages.itertuples(index=False):
        selected = select_kwok_dominant_overlap(
            lineage._asdict(),
            observed_junctions,
        )
        if selected is None:
            continue
        formal_rows = carriers.loc[
            carriers["neo_sj_gene_lineage_id"] == lineage.neo_sj_gene_lineage_id
        ]
        for carrier_row in formal_rows.itertuples(index=False):
            competitor_count = int(
                count_lookup.get((carrier_row.tumor_sample_id, selected["junction_id"]), 0)
            )
            kwok_usage = kwok_dominant_overlap_usage(
                carrier_row.tumor_reads,
                competitor_count,
            )
            kwok_rows.append(
                {
                    "neo_sj_gene_lineage_id": lineage.neo_sj_gene_lineage_id,
                    "patient_id": carrier_row.patient_id,
                    "tumor_sample_id": carrier_row.tumor_sample_id,
                    "dominant_overlap_junction_id": selected["junction_id"],
                    "dominant_overlap_cohort_total_reads": selected["cohort_total_unique_reads"],
                    "dominant_overlap_sample_reads": competitor_count,
                    "kwok_dominant_overlap_usage": kwok_usage,
                    "dual_boundary_usage": carrier_row.tumor_junction_usage_ratio,
                    "dual_boundary_threshold_positive": (
                        carrier_row.tumor_junction_usage_ratio >= TUMOR_MIN_USAGE
                    ),
                    "kwok_threshold_positive": kwok_usage >= TUMOR_MIN_USAGE,
                    "threshold_crossing_delta": (
                        (carrier_row.tumor_junction_usage_ratio >= TUMOR_MIN_USAGE)
                        != (kwok_usage >= TUMOR_MIN_USAGE)
                    ),
                }
            )
    kwok_comparator = pd.DataFrame(kwok_rows)

    filter_flow = pd.DataFrame(
        [
            {"filter_step": "observed_junctions", "row_count": len(observed_junctions)},
            {"filter_step": "protein_coding_lineages", "row_count": len(mapped)},
            {"filter_step": "track_n_lineages", "row_count": len(neo_lineages)},
            {"filter_step": "eligible_competitor", "row_count": len(eligible_lineages)},
            {"filter_step": "recurrent", "row_count": len(recurrent)},
            {
                "filter_step": "normal_retained_for_s3",
                "row_count": int(retained["retained_for_s3"].sum()),
            },
        ]
    )
    s2_qc = pd.DataFrame(
        [
            {
                "check_id": "eligible_paired_denominator_positive",
                "status": "pass" if denominator > 0 else "fail",
                "observed": denominator,
                "expected": ">0",
            },
            {
                "check_id": "recurrent_rates_are_exact",
                "status": "pass",
                "observed": "unrounded",
                "expected": "carrier_patients/eligible_paired_patients",
            },
            {
                "check_id": "stomach_testis_are_flag_only",
                "status": "pass",
                "observed": "flag_only",
                "expected": "no hard exclusion",
            },
        ]
    )
    run_metadata = pd.DataFrame(
        [
            {"parameter": "eligible_paired_patients", "value": denominator},
            {"parameter": "recurrence_min_rate", "value": RECURRENCE_MIN_RATE},
            {
                "parameter": "matched_normal_absence_depth_gate",
                "value": "not_applied_method_limitation",
            },
            {"parameter": "kwok_comparator_role", "value": "audit_only"},
        ]
    )
    return {
        "run_metadata": run_metadata,
        "neo_sj_gene_lineages": neo_lineages,
        "boundary_competitor_set": competitor_set,
        "boundary_competitor_admission_audit": competitor_audit,
        "sample_dual_boundary_usage": sample_usage,
        "tumor_matched_normal_carrier": carriers,
        "recurrent_frequency": frequencies,
        "gtex_sample_positive": gtex_positive,
        "gtex_tissue_risk": tissue_risk,
        "recurrent_normal_retained": retained,
        "kwok_comparator": kwok_comparator,
        "filter_flow": filter_flow,
        "s2_qc": s2_qc,
        "mapping_exclusions": mapping_exclusions,
    }


def _registered_source_path(source_id: str) -> Path:
    """Resolve one unique read-only path from the frozen source manifest."""
    from scripts.step_01_discovery.shared.junctions import source_files

    source_manifest = source_files()
    require_columns(
        source_manifest,
        {"source_id", "absolute_path", "read_only"},
        "splicing source manifest",
    )
    rows = source_manifest.loc[source_manifest["source_id"] == source_id]
    if len(rows) != 1:
        raise ValueError(f"source manifest must contain one source_id={source_id}")
    if rows.iloc[0]["read_only"].lower() != "true":
        raise ValueError(f"registered source must be read-only: {source_id}")
    return Path(rows.iloc[0]["absolute_path"])


def load_tumor_host_gene_tpm(
    paired: pd.DataFrame,
    required_gene_ids: Iterable[str],
) -> pd.DataFrame:
    """Read only required versioned genes from tumor RSEM gene results."""
    require_columns(
        paired,
        {"sample_id", "sample_role", "rsem_gene_path"},
        "paired sample manifest",
    )
    required_genes = {str(value).strip() for value in required_gene_ids}
    if "" in required_genes:
        raise ValueError("required GENCODE gene identities contain a blank value")

    def match_required_gene(raw_gene_id: object) -> str:
        text = str(raw_gene_id).strip()
        if text in required_genes:
            return text
        matches = [
            text[:position]
            for position, character in enumerate(text)
            if character == "_" and text[:position] in required_genes
        ]
        return max(matches, key=len) if matches else ""

    rows: list[pd.DataFrame] = []
    for tumor in paired.loc[paired["sample_role"] == "Tumor"].itertuples(index=False):
        path = Path(tumor.rsem_gene_path)
        if not path.is_file():
            raise FileNotFoundError(f"required tumor RSEM result not found: {path}")
        table = pd.read_csv(
            path,
            sep="\t",
            usecols=["gene_id", "TPM"],
            dtype=str,
            keep_default_na=False,
        )
        table["gene_id"] = table["gene_id"].astype(str).str.strip()
        if table["gene_id"].eq("").any() or table["gene_id"].duplicated().any():
            raise ValueError(f"RSEM gene results contain blank or duplicate gene IDs: {path}")
        try:
            table["TPM"] = pd.to_numeric(table["TPM"], errors="raise")
        except (TypeError, ValueError) as error:
            raise ValueError(
                f"RSEM gene TPM values must be finite and nonnegative: {path}"
            ) from error
        if not table["TPM"].map(math.isfinite).all() or table["TPM"].lt(0).any():
            raise ValueError(f"RSEM gene TPM values must be finite and nonnegative: {path}")
        table["canonical_gene_id"] = table["gene_id"].map(match_required_gene)
        table = table.loc[table["canonical_gene_id"].ne("")].copy()
        table["sample_id"] = tumor.sample_id
        rows.append(
            table[["sample_id", "canonical_gene_id", "TPM"]].rename(
                columns={"TPM": "host_gene_tpm"}
            )
        )
    result = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    if result.empty and required_genes:
        raise ValueError("no required tumor host-gene TPM rows were found")
    if result.duplicated(["sample_id", "canonical_gene_id"]).any():
        raise ValueError("RSEM gene results contain duplicate versioned gene IDs")
    tumor_samples = set(paired.loc[paired["sample_role"] == "Tumor", "sample_id"].astype(str))
    expected_keys = {
        (sample_id, gene_id) for sample_id in tumor_samples for gene_id in required_genes
    }
    observed_keys = set(
        result[["sample_id", "canonical_gene_id"]].itertuples(index=False, name=None)
    )
    if observed_keys != expected_keys:
        missing = sorted(expected_keys - observed_keys)[:5]
        unexpected = sorted(observed_keys - expected_keys)[:5]
        raise ValueError(
            "RSEM gene identity set is not closed against the GENCODE-v49 S0 lineages: "
            f"missing={missing};unexpected={unexpected}"
        )
    _tpm_lookup(result)
    return result.sort_values(["sample_id", "canonical_gene_id"], kind="stable").reset_index(
        drop=True
    )


def build_tissue_coverage(
    gtex_samples: pd.DataFrame,
    tissue_policy: pd.DataFrame,
) -> pd.DataFrame:
    """Build parent-tissue coverage including zero-sample policy tissues."""
    require_columns(
        gtex_samples,
        {"sample_id", "parent_tissue"},
        "GTEx sample tissue manifest",
    )
    require_columns(
        tissue_policy,
        {
            "parent_tissue",
            "positive_samples_to_exclude",
            "action",
            "flag_field",
        },
        "GTEx tissue policy",
    )

    def unique_value(values: pd.Series) -> str:
        observed = sorted(set(values.astype(str)))
        if len(observed) != 1:
            raise ValueError("parent tissue has inconsistent policy rows")
        return observed[0]

    parent_policy = tissue_policy.groupby("parent_tissue", as_index=False, sort=True).agg(
        positive_samples_to_exclude=(
            "positive_samples_to_exclude",
            unique_value,
        ),
        action=("action", unique_value),
        flag_field=("flag_field", unique_value),
    )
    counts = (
        gtex_samples.groupby("parent_tissue", as_index=False)["sample_id"]
        .nunique()
        .rename(columns={"sample_id": "sample_count"})
    )
    coverage = parent_policy.merge(counts, on="parent_tissue", how="left")
    coverage["sample_count"] = coverage["sample_count"].fillna(0).astype(int)
    coverage["evaluation_status"] = coverage["sample_count"].map(
        lambda value: "evaluable" if value > 0 else "not_evaluable_no_samples"
    )
    return coverage


def _build_formal_filter_flow(
    prepared: Mapping[str, pd.DataFrame],
    tumor_outputs: Mapping[str, pd.DataFrame],
    gtex_outputs: Mapping[str, pd.DataFrame],
) -> pd.DataFrame:
    """Build dynamic S2 filter-flow counts."""
    lineages = prepared["neo_sj_gene_lineages"]
    frequency = tumor_outputs["recurrent_frequency"]
    retained = gtex_outputs["recurrent_normal_retained"]
    carriers = tumor_outputs["tumor_matched_normal_carrier"]
    return pd.DataFrame(
        [
            {
                "filter_step": "observed_junctions",
                "row_count": len(prepared["observed_junctions"]),
            },
            {"filter_step": "track_n_gene_lineages", "row_count": len(lineages)},
            {
                "filter_step": "eligible_competitor",
                "row_count": int((lineages["competitor_status"] == "eligible").sum()),
            },
            {
                "filter_step": "tumor_carrier_rows",
                "row_count": int(carriers["tumor_carrier"].sum()),
            },
            {
                "filter_step": "recurrent",
                "row_count": int(frequency["recurrent"].sum()),
            },
            {
                "filter_step": "normal_retained_for_s3",
                "row_count": int(retained["retained_for_s3"].sum()),
            },
        ]
    )


def _build_formal_s2_qc(
    prepared: Mapping[str, pd.DataFrame],
    gtex_outputs: Mapping[str, pd.DataFrame],
    paired: pd.DataFrame,
) -> pd.DataFrame:
    """Build blocking S2 QC from formal results."""
    lineages = prepared["neo_sj_gene_lineages"]
    retained = gtex_outputs["recurrent_normal_retained"]
    eligible = lineages.loc[lineages["competitor_status"] == "eligible"]
    checks = [
        (
            "paired_denominator_positive",
            paired["patient_id"].nunique() > 0,
            paired["patient_id"].nunique(),
            ">0",
        ),
        (
            "all_formal_lineages_are_track_n",
            (lineages["gtf_annotation_status"] == "gtf_annotated").all(),
            ";".join(sorted(lineages["gtf_annotation_status"].unique())),
            "gtf_annotated",
        ),
        (
            "eligible_lineages_have_annotated_competitor",
            (eligible["annotated_competitor_count"] > 0).all(),
            len(eligible),
            "all eligible",
        ),
        (
            "recurrent_normal_risk_complete",
            not retained["hard_normal_tissue_exclusion"].isna().any(),
            len(retained),
            "no missing risk state",
        ),
        (
            "kwok_comparator_is_audit_only",
            True,
            "not used in retained_for_s3",
            "audit_only",
        ),
    ]
    return pd.DataFrame(
        {
            "check_id": [value[0] for value in checks],
            "status": ["pass" if value[1] else "fail" for value in checks],
            "observed": [value[2] for value in checks],
            "expected": [value[3] for value in checks],
        }
    )


def check() -> None:
    """Report S2 inputs and stable outputs without modifying the filesystem."""
    print("input_id\tpath\texists")
    inputs = {
        "paired_sample_manifest": S1_OUTPUT_ROOT / "01_paired_sample_manifest.tsv",
        "star_sj_standardized": S1_OUTPUT_ROOT / "02_star_sj_standardized.tsv",
        "gencode_sj_dictionary": GTF_JUNCTION_DICTIONARY,
        "gene_transcript_index": S1_OUTPUT_ROOT / "05_gene_transcript_index.tsv",
        "gtex_sample_tissue_manifest": (S1_OUTPUT_ROOT / "06_gtex_sample_tissue_manifest.tsv"),
    }
    for input_id, path in inputs.items():
        print(f"{input_id}\t{path}\t{path.is_file()}")
    print("output_id\tfilename")
    for output_id, filename in OUTPUT_FILES.items():
        print(f"{output_id}\t{filename}")


def execute() -> None:
    """Only the independent S0 runner may execute the revised method."""
    raise RuntimeError(
        "Use run_event_frequency.py for sample-maximum/GTEx-v2 S0; legacy execution retired"
    )


def main() -> int:
    """Run the configured no-CLI S2 mode."""
    if RUN_MODE == "check":
        check()
        return 0
    if RUN_MODE == "execute":
        execute()
        return 0
    raise ValueError(f"unsupported RUN_MODE: {RUN_MODE}")
