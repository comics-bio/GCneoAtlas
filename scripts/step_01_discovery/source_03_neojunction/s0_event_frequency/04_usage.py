#!/usr/bin/env python3
# Biological logic | Neojunctions | S0 Event frequency
# Orient donor and acceptor boundaries by transcript strand and calculate usage against the fixed
# competitor sets at both boundaries.
# Preserve these values for comparison.
# The active paired carrier calculation uses a sample-specific maximum overlapping
# reference instead.

"""04: Gene-aware dual-boundary junction usage functions for Splicing S0."""

from __future__ import annotations

from collections.abc import Mapping

import pandas as pd

# ============================================================
# Script: 04_usage.py
# Purpose: Define fixed competitor sets and dual-boundary SJ usage.
# Input: Junction-gene lineages and per-sample junction counts.
# Output: In-memory competitor and usage records for the S2 runner.
# Env: Python 3.10+, pandas
# Author: Junhao Huang
# Date: 2026-07-12
# ============================================================

# ======================== PARAMETERS ========================
ANNOTATED_STATUS = "gtf_annotated"
UNANNOTATED_STATUS = "gtf_unannotated"
ELIGIBLE_STATUS = "eligible"
NO_ANNOTATED_COMPETITOR_STATUS = "excluded_no_annotated_competitor"
JUNCTION_REQUIRED_COLUMNS = {
    "junction_id",
    "canonical_gene_id",
    "chromosome",
    "strand",
    "intron_start_1based",
    "intron_end_1based",
    "gtf_annotation_status",
    "cohort_total_unique_reads",
}
NEO_REQUIRED_COLUMNS = {
    "neo_sj_gene_lineage_id",
    "junction_id",
    "canonical_gene_id",
}
GTF_JUNCTION_REQUIRED_COLUMNS = {
    "chromosome",
    "strand",
    "intron_start_1based",
    "intron_end_1based",
    "gene_id",
    "transcript_id",
}
EXACT_SAME_GENE_STATUS = "gtf_exact_same_gene"
OTHER_GENE_STATUS = "gtf_annotated_other_gene"
UNANNOTATED_SPAN_STATUS = "gtf_unannotated_span_compatible"
# ============================================================


def _require_columns(table: pd.DataFrame, required: set[str], label: str) -> None:
    """Reject an incomplete table contract."""
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValueError(f"{label} missing columns: {','.join(missing)}")


def transcript_boundaries(
    intron_start_1based: int,
    intron_end_1based: int,
    strand: str,
) -> tuple[int, int]:
    """Return transcript-oriented donor and acceptor intron boundaries."""
    start = int(intron_start_1based)
    end = int(intron_end_1based)
    if start < 1 or end < start:
        raise ValueError("intron coordinates must be positive and ascending")
    if strand == "+":
        return start, end
    if strand == "-":
        return end, start
    raise ValueError("strand must be + or -")


def _validated_counts(counts: Mapping[str, int], label: str) -> dict[str, int]:
    """Normalize nonnegative integer competitor counts."""
    normalized: dict[str, int] = {}
    for junction_id, value in counts.items():
        count = int(value)
        if count < 0 or count != value:
            raise ValueError(f"{label} competitor counts must be nonnegative integers")
        normalized[str(junction_id)] = count
    return normalized


def compute_dual_boundary_usage(
    neo_count: int,
    donor_competitor_counts: Mapping[str, int],
    acceptor_competitor_counts: Mapping[str, int],
) -> dict[str, float | int | bool | str]:
    """Compute side-specific usage and retain the conservative lower value."""
    neo_count = int(neo_count)
    if neo_count < 0:
        raise ValueError("neo-SJ count must be nonnegative")
    donor_counts = _validated_counts(donor_competitor_counts, "donor")
    acceptor_counts = _validated_counts(acceptor_competitor_counts, "acceptor")
    output: dict[str, float | int | bool | str] = {"neo_count": neo_count}
    informative_sides: list[tuple[float, int, str]] = []
    for side, counts in (
        ("donor", donor_counts),
        ("acceptor", acceptor_counts),
    ):
        depth = neo_count + sum(counts.values())
        informative = len(counts) > 0
        usage = neo_count / depth if depth else 0.0
        output[f"{side}_depth"] = depth
        output[f"{side}_usage"] = usage
        output[f"{side}_informative"] = informative
        if informative:
            informative_sides.append((usage, depth, side))
    if not informative_sides:
        raise ValueError("neo-SJ has no informative boundary competitor")
    primary_usage, primary_depth, primary_side = min(
        informative_sides,
        key=lambda item: (item[0], item[2]),
    )
    output["junction_usage_ratio"] = primary_usage
    output["primary_boundary_depth"] = primary_depth
    output["primary_boundary_side"] = primary_side

    union_counts = dict(donor_counts)
    for junction_id, count in acceptor_counts.items():
        if junction_id in union_counts and union_counts[junction_id] != count:
            raise ValueError("competitor count differs between boundary sets")
        union_counts[junction_id] = count
    union_depth = neo_count + sum(union_counts.values())
    output["boundary_union_depth_audit"] = union_depth
    output["boundary_union_usage_audit"] = neo_count / union_depth if union_depth else 0.0
    return output


def build_fixed_competitor_universe(
    junctions: pd.DataFrame,
    neo_lineages: pd.DataFrame,
    gtf_junction_lineages: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build lineage-specific fixed competitors plus the complete admission audit."""
    _require_columns(junctions, JUNCTION_REQUIRED_COLUMNS, "junction lineage table")
    _require_columns(neo_lineages, NEO_REQUIRED_COLUMNS, "neo-SJ lineage table")
    _require_columns(
        gtf_junction_lineages,
        GTF_JUNCTION_REQUIRED_COLUMNS,
        "GTF junction lineage table",
    )
    if junctions.duplicated(["junction_id", "canonical_gene_id"]).any():
        raise ValueError("junction-gene lineage rows must be unique")
    if neo_lineages["neo_sj_gene_lineage_id"].duplicated().any():
        raise ValueError("neo-SJ gene lineage IDs must be unique")
    gtf_key = [
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "gene_id",
        "transcript_id",
    ]
    if gtf_junction_lineages.duplicated(gtf_key).any():
        raise ValueError("GTF transcript-junction lineage rows must be unique")
    unknown_status = set(junctions["gtf_annotation_status"]) - {
        ANNOTATED_STATUS,
        UNANNOTATED_STATUS,
    }
    if unknown_status:
        raise ValueError(f"unknown GTF annotation status: {sorted(unknown_status)}")

    indexed = junctions.copy()
    indexed["cohort_total_unique_reads"] = pd.to_numeric(
        indexed["cohort_total_unique_reads"], errors="raise"
    ).astype("int64")
    if (indexed["cohort_total_unique_reads"] < 0).any():
        raise ValueError("junction cohort unique-read support must be nonnegative")
    for column in ("intron_start_1based", "intron_end_1based"):
        indexed[column] = pd.to_numeric(indexed[column], errors="raise").astype("int64")
    invalid_coordinates = indexed["intron_start_1based"].lt(1) | indexed["intron_end_1based"].lt(
        indexed["intron_start_1based"]
    )
    if invalid_coordinates.any():
        raise ValueError("intron coordinates must be positive and ascending")
    unknown_strands = set(indexed["strand"].astype(str)) - {"+", "-"}
    if unknown_strands:
        raise ValueError("strand must be + or -")
    plus_strand = indexed["strand"].eq("+")
    indexed["donor_boundary"] = indexed["intron_start_1based"].where(
        plus_strand, indexed["intron_end_1based"]
    )
    indexed["acceptor_boundary"] = indexed["intron_end_1based"].where(
        plus_strand, indexed["intron_start_1based"]
    )

    gtf = gtf_junction_lineages.copy()
    for column in ("intron_start_1based", "intron_end_1based"):
        gtf[column] = pd.to_numeric(gtf[column], errors="raise").astype(int)
    relation_key = [
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
    ]
    gtf_groups = {key: group for key, group in gtf.groupby(relation_key, sort=False)}

    universe_rows: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []
    eligibility_rows: list[dict[str, object]] = []
    for neo in neo_lineages.itertuples(index=False):
        matching_neo = indexed.loc[
            (indexed["junction_id"] == neo.junction_id)
            & (indexed["canonical_gene_id"] == neo.canonical_gene_id)
        ]
        if len(matching_neo) != 1:
            raise ValueError("neo-SJ lineage must resolve to one junction-gene lineage row")
        neo_row = matching_neo.iloc[0]
        candidates = indexed.loc[
            (indexed["canonical_gene_id"] == neo.canonical_gene_id)
            & (indexed["chromosome"] == neo_row["chromosome"])
            & (indexed["strand"] == neo_row["strand"])
            & (indexed["junction_id"] != neo.junction_id)
        ]
        lineage_rows: list[dict[str, object]] = []
        for side in ("donor", "acceptor"):
            boundary_column = f"{side}_boundary"
            matches = candidates.loc[candidates[boundary_column] == neo_row[boundary_column]]
            for competitor in matches.itertuples(index=False):
                key = (
                    str(competitor.chromosome),
                    str(competitor.strand),
                    int(competitor.intron_start_1based),
                    int(competitor.intron_end_1based),
                )
                relations = gtf_groups.get(key, gtf.iloc[0:0])
                same_gene_relations = relations.loc[
                    relations["gene_id"].eq(str(neo.canonical_gene_id))
                ]
                if competitor.gtf_annotation_status == ANNOTATED_STATUS:
                    if relations.empty:
                        raise ValueError(
                            "GTF-annotated competitor lacks an exact dictionary relation"
                        )
                    admitted = not same_gene_relations.empty
                    relation_status = EXACT_SAME_GENE_STATUS if admitted else OTHER_GENE_STATUS
                else:
                    if not relations.empty:
                        raise ValueError(
                            "GTF-unannotated competitor has an exact dictionary relation"
                        )
                    admitted = True
                    relation_status = UNANNOTATED_SPAN_STATUS
                unique_read_supported = int(competitor.cohort_total_unique_reads) > 0
                admitted = bool(admitted and unique_read_supported)
                row = {
                    "neo_sj_gene_lineage_id": neo.neo_sj_gene_lineage_id,
                    "neo_junction_id": neo.junction_id,
                    "canonical_gene_id": neo.canonical_gene_id,
                    "strand": neo_row["strand"],
                    "boundary_side": side,
                    "boundary_coordinate": int(neo_row[boundary_column]),
                    "competitor_junction_id": competitor.junction_id,
                    "competitor_gtf_annotation_status": (competitor.gtf_annotation_status),
                    "competitor_gene_relation_status": relation_status,
                    "competitor_admitted": admitted,
                    "competitor_cohort_total_unique_reads": int(
                        competitor.cohort_total_unique_reads
                    ),
                    "competitor_unique_read_supported": unique_read_supported,
                    "competitor_gtf_gene_count": int(relations["gene_id"].nunique()),
                    "competitor_gtf_transcript_count": int(relations["transcript_id"].nunique()),
                    "competitor_same_gene_transcript_count": int(
                        same_gene_relations["transcript_id"].nunique()
                    ),
                    "competitor_multi_gene_annotation": bool(relations["gene_id"].nunique() > 1),
                }
                audit_rows.append(row)
                if admitted:
                    lineage_rows.append(row)
        universe_rows.extend(lineage_rows)
        annotated_count = sum(
            row["competitor_gene_relation_status"] == EXACT_SAME_GENE_STATUS for row in lineage_rows
        )
        eligibility_rows.append(
            {
                "neo_sj_gene_lineage_id": neo.neo_sj_gene_lineage_id,
                "neo_junction_id": neo.junction_id,
                "canonical_gene_id": neo.canonical_gene_id,
                "competitor_count": len(lineage_rows),
                "annotated_competitor_count": annotated_count,
                "competitor_status": (
                    ELIGIBLE_STATUS if annotated_count > 0 else NO_ANNOTATED_COMPETITOR_STATUS
                ),
            }
        )

    universe_columns = [
        "neo_sj_gene_lineage_id",
        "neo_junction_id",
        "canonical_gene_id",
        "strand",
        "boundary_side",
        "boundary_coordinate",
        "competitor_junction_id",
        "competitor_gtf_annotation_status",
        "competitor_gene_relation_status",
        "competitor_admitted",
        "competitor_cohort_total_unique_reads",
        "competitor_unique_read_supported",
        "competitor_gtf_gene_count",
        "competitor_gtf_transcript_count",
        "competitor_same_gene_transcript_count",
        "competitor_multi_gene_annotation",
    ]
    universe = pd.DataFrame(universe_rows, columns=universe_columns)
    if not universe.empty:
        universe = universe.sort_values(
            [
                "neo_sj_gene_lineage_id",
                "boundary_side",
                "competitor_junction_id",
            ],
            kind="stable",
        ).reset_index(drop=True)
    eligibility = pd.DataFrame(eligibility_rows).sort_values(
        "neo_sj_gene_lineage_id", kind="stable"
    )
    audit = pd.DataFrame(audit_rows, columns=universe_columns)
    if not audit.empty:
        audit = audit.sort_values(
            [
                "neo_sj_gene_lineage_id",
                "boundary_side",
                "competitor_junction_id",
            ],
            kind="stable",
        ).reset_index(drop=True)
    return universe, eligibility.reset_index(drop=True), audit
