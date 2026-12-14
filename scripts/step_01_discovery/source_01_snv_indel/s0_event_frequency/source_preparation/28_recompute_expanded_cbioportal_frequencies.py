# Biological logic | SNVs and indels | S0 Source preparation
# Recompute gene and protein-change recurrence in the expanded assay-aware patient universe.
# Compare each event with COSMIC and keep separate indicators for detection in both resources and
# recurrence at 1% in either or both.
# Partial overlap alone cannot merge hotspot identities.

"""Recount assay-aware mutation recurrence and compare the expanded discovery set."""

from pathlib import Path
from datetime import datetime, timezone
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import importlib.util
import json
import resource
import pandas as pd

# =============================================================================
# Parameters
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[5]
BRANCH = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL"
ROOT = BRANCH / "08_cbioportal_expansion"
INPUT = ROOT / "01_input"
OUTPUT = ROOT / "02_output"
BASELINE = BRANCH / "01_input"
COSMIC = BRANCH / "05_cosmic_v104"
MIN_FREQUENCY = 0.01
MEMORY_LIMIT_GIB = 12
ALIAS_REVIEW_MIN_SHARED_VARIANTS = 10
ALIAS_REVIEW_MIN_SMALLER_FRACTION = 0.5
NEW_STUDIES = {
    "msk_impact_50k_2026",
    "pancan_pcawg_2020",
    "pog570_bcgsc_2020",
    "metastatic_solid_tumors_mich_2017",
}
KEYS = ["event_id", "gene_symbol", "protein_change"]
METRICS = ["n_positive", "n_evaluable", "frequency"]

spec = importlib.util.spec_from_file_location(
    "assay_frequencies", Path(__file__).with_name("02_compute_assay_aware_frequencies.py")
)
frequency_module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(frequency_module)
summarize_scope = frequency_module.summarize_scope


def read_table(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def is_hotspot(table):
    return table.frequency.ge(MIN_FREQUENCY) & ~table.protein_change.str.fullmatch(
        r"p\.[A-Z][0-9]+\*"
    )


def main():
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT_GIB * 1024**3,) * 2)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    assert json.loads((INPUT / "metadata.json").read_text())["status"] == "complete"
    samples = read_table(INPUT / "01_sample_manifest.tsv")
    mutations = read_table(INPUT / "02_mutation_records.tsv.gz")
    panels = read_table(INPUT / "03_panel_genes.tsv")
    old_samples = read_table(BASELINE / "01_sample_manifest.tsv")
    old_mutations = read_table(BASELINE / "02_mutation_records.tsv")
    old_primary = old_samples[
        old_samples.retained_primary.eq("true") & old_samples.study_id.ne("stad_tcga")
    ]
    primary = samples[samples.retained_primary.eq("true") & samples.study_id.ne("stad_tcga")]
    baseline_patients = old_primary.global_patient_id.nunique()
    assert set(old_primary.global_patient_id).issubset(primary.global_patient_id)
    cosmic_events = pd.read_csv(COSMIC / "02_output/05_cosmic_event_frequency.tsv.gz", sep="\t")
    assert cosmic_events.n_evaluable.nunique() == 1
    cosmic_denominator = int(cosmic_events.n_evaluable.iloc[0])
    targets = pd.concat(
        [mutations.loc[mutations.protein_event_valid.eq("true"), KEYS], cosmic_events[KEYS]]
    ).drop_duplicates()
    assert targets.event_id.is_unique
    genes = sorted(set(mutations.gene_symbol) | set(panels.gene_symbol) | set(targets.gene_symbol))
    gene, events = summarize_scope(
        primary, mutations, panels, genes, "cBioPortal_15study_non_TCGA", "discovery", targets
    )
    old_gene, old_events = summarize_scope(
        old_primary,
        old_mutations,
        panels,
        genes,
        "cBioPortal_11study_non_TCGA",
        "baseline",
        targets,
    )
    hotspots, old_hotspots = (
        events[is_hotspot(events)].copy(),
        old_events[is_hotspot(old_events)].copy(),
    )
    previous_hotspots = pd.read_csv(
        COSMIC / "02_output/07_cosmic_cbioportal_hotspots.tsv", sep="\t"
    )
    expected_old_ids = set(
        previous_hotspots.loc[
            previous_hotspots.frequency_discovery_cbioportal.ge(MIN_FREQUENCY), "event_id"
        ]
    )
    assert set(old_hotspots.event_id) == expected_old_ids, (
        "Frozen 11-study hotspot membership must reproduce"
    )
    gene = gene.sort_values(
        ["frequency", "n_positive", "gene_symbol"], ascending=[False, False, True]
    )
    gene.to_csv(OUTPUT / "01_gene_frequencies.tsv", sep="\t", index=False)
    events.to_csv(OUTPUT / "02_exact_protein_event_frequencies.tsv.gz", sep="\t", index=False)
    hotspots.sort_values(["frequency", "event_id"], ascending=[False, True]).to_csv(
        OUTPUT / "03_nonstop_hotspots.tsv", sep="\t", index=False
    )

    # Old/new numerical changes include all threshold crossings in either version.
    compare_targets = targets[
        targets.event_id.isin(set(hotspots.event_id) | set(old_hotspots.event_id))
    ]
    comparison = old_events[old_events.event_id.isin(compare_targets.event_id)][
        KEYS + METRICS
    ].merge(events[KEYS + METRICS], on=KEYS, suffixes=("_old", "_new"), validate="one_to_one")
    comparison["old_ge1pct"] = comparison.frequency_old.ge(MIN_FREQUENCY)
    comparison["new_ge1pct"] = comparison.frequency_new.ge(MIN_FREQUENCY)
    comparison["status"] = "retained"
    comparison.loc[~comparison.old_ge1pct, "status"] = "new_ge1pct"
    comparison.loc[~comparison.new_ge1pct, "status"] = "below_1pct_after_expansion"
    comparison["n_positive_delta"] = comparison.n_positive_new - comparison.n_positive_old
    comparison["n_evaluable_delta"] = comparison.n_evaluable_new - comparison.n_evaluable_old
    comparison.to_csv(OUTPUT / "04_hotspot_change_comparison.tsv", sep="\t", index=False)
    gene_comparison = old_gene[["gene_symbol"] + METRICS].merge(
        gene[["gene_symbol"] + METRICS],
        on="gene_symbol",
        suffixes=("_old", "_new"),
        validate="one_to_one",
    )
    gene_comparison.to_csv(OUTPUT / "05_gene_change_comparison.tsv", sep="\t", index=False)

    # Cross-resource groups use the accepted COSV/patient-carrier equivalence rule.
    candidate_ids = set(hotspots.event_id) | set(
        cosmic_events.loc[is_hotspot(cosmic_events), "event_id"]
    )
    combined = events[events.event_id.isin(candidate_ids)][KEYS + METRICS].merge(
        cosmic_events[KEYS + METRICS],
        on=KEYS,
        how="left",
        suffixes=("_cbioportal", "_cosmic"),
        validate="one_to_one",
    )
    combined.n_positive_cosmic = combined.n_positive_cosmic.fillna(0).astype(int)
    combined.n_evaluable_cosmic = combined.n_evaluable_cosmic.fillna(cosmic_denominator).astype(int)
    combined.frequency_cosmic = combined.n_positive_cosmic / combined.n_evaluable_cosmic
    combined["cbioportal_ge1pct"] = combined.frequency_cbioportal.ge(MIN_FREQUENCY)
    combined["cosmic_ge1pct"] = combined.frequency_cosmic.ge(MIN_FREQUENCY)
    combined["both_detected"] = combined.n_positive_cbioportal.gt(
        0
    ) & combined.n_positive_cosmic.gt(0)
    combined["both_ge1pct"] = combined.cbioportal_ge1pct & combined.cosmic_ge1pct
    cosmic_records = pd.read_csv(
        COSMIC / "01_input/05_included_somatic_records.tsv.gz",
        sep="\t",
        dtype=str,
        keep_default_na=False,
        usecols=["event_id", "gene_symbol", "patient_id", "GENOMIC_MUTATION_ID"],
    )
    selected = cosmic_records[cosmic_records.event_id.isin(candidate_ids)]
    assert selected.GENOMIC_MUTATION_ID.ne("").all()
    signatures = {}
    for event, part in selected.groupby("event_id"):
        signature = (
            part.gene_symbol.iloc[0],
            frozenset(zip(part.patient_id, part.GENOMIC_MUTATION_ID)),
        )
        signatures.setdefault(signature, []).append(event)
    alias_rows = []
    for (gene_symbol, carriers), members in signatures.items():
        group_id = (
            "COSMIC_variant_set:"
            + gene_symbol
            + ":"
            + ",".join(sorted({variant for _, variant in carriers}))
        )
        for member in members:
            alias_rows.append(
                {
                    "event_id": member,
                    "identity_group_id": group_id,
                    "identity_rule": "identical_gene_and_COSV_patient_carrier_set",
                }
            )
    observed_cosmic = set(selected.event_id)
    for event in candidate_ids - observed_cosmic:
        alias_rows.append(
            {
                "event_id": event,
                "identity_group_id": "cBioPortal_protein:" + event,
                "identity_rule": "no_COSMIC_record_original_cBioPortal_event_retained",
            }
        )
    aliases = pd.DataFrame(alias_rows)
    assert aliases.event_id.is_unique and set(aliases.event_id) == candidate_ids
    combined = combined.merge(aliases, on="event_id", validate="one_to_one")
    combined.to_csv(OUTPUT / "06_cross_resource_annotation_frequencies.tsv", sep="\t", index=False)
    groups = (
        combined.sort_values(
            ["identity_group_id", "frequency_cbioportal", "event_id"], ascending=[True, False, True]
        )
        .drop_duplicates("identity_group_id")
        .copy()
    )
    groups["n_protein_annotations"] = groups.identity_group_id.map(
        combined.groupby("identity_group_id").size()
    )
    groups["display_label"] = groups.event_id
    groups["mutation_type"] = "missense"
    groups.loc[groups.protein_change.str.contains("fs", regex=False), "mutation_type"] = (
        "frameshift"
    )
    groups.loc[
        groups.protein_change.str.contains("del|ins|dup")
        & ~groups.protein_change.str.contains("fs"),
        "mutation_type",
    ] = "in_frame_indel"
    old_groups = pd.read_csv(COSMIC / "02_output/17_nonredundant_hotspot_groups.tsv", sep="\t")
    groups["status_vs_95"] = groups.identity_group_id.isin(old_groups.identity_group_id).map(
        {True: "retained", False: "added"}
    )
    groups.to_csv(OUTPUT / "07_cross_resource_hotspot_groups.tsv", sep="\t", index=False)
    old_group_comparison = old_groups[
        [
            "identity_group_id",
            "display_label",
            "n_positive_discovery_cbioportal",
            "n_evaluable_discovery_cbioportal",
            "frequency_discovery_cbioportal",
        ]
    ].rename(
        columns={
            x: x.replace("discovery_cbioportal", "cbioportal_old")
            for x in old_groups.columns
            if "discovery_cbioportal" in x
        }
    )
    old_group_comparison = old_group_comparison.merge(
        groups[["identity_group_id", "display_label"] + [x + "_cbioportal" for x in METRICS]],
        on="identity_group_id",
        how="outer",
        suffixes=("_old", "_new"),
        indicator=True,
        validate="one_to_one",
    )
    old_group_comparison.to_csv(
        OUTPUT / "08_cross_resource_group_changes.tsv", sep="\t", index=False
    )

    # Show whether new patients or updated records for shared MSK patients cause changes.
    additional_samples = primary[~primary.global_patient_id.isin(old_primary.global_patient_id)]
    old_preferred = pd.concat([old_primary, additional_samples], ignore_index=True)
    _, old_preferred_events = summarize_scope(
        old_preferred,
        mutations,
        panels,
        genes,
        "expanded_old_source_priority",
        "source_priority_sensitivity",
        targets,
    )
    sensitivity = events[events.event_id.isin(compare_targets.event_id)][KEYS + METRICS].merge(
        old_preferred_events[KEYS + METRICS],
        on=KEYS,
        suffixes=("_new_source_priority", "_old_source_priority"),
        validate="one_to_one",
    )
    sensitivity.to_csv(OUTPUT / "09_source_priority_sensitivity.tsv", sep="\t", index=False)

    study_genes, study_events, study_rows = [], [], []
    scope_targets = targets[
        targets.event_id.isin(candidate_ids | set(old_hotspots.event_id) | set(old_groups.event_id))
    ]
    for study, selected_samples in samples[samples.study_id.ne("stad_tcga")].groupby("study_id"):
        sg, se = summarize_scope(
            selected_samples,
            mutations,
            panels,
            genes,
            study,
            "study_before_cross_study_deduplication",
            scope_targets,
        )
        study_genes.append(sg)
        study_events.append(se)
        retained = selected_samples[selected_samples.retained_primary.eq("true")]
        study_rows.append(
            {
                "study_id": study,
                "assay_class": selected_samples.assay_class.iloc[0],
                "n_selected_samples": len(selected_samples),
                "n_selected_patients": selected_samples.global_patient_id.nunique(),
                "n_primary_samples": len(retained),
                "n_primary_patients": retained.global_patient_id.nunique(),
                "new_study": study in NEW_STUDIES,
            }
        )
    pd.DataFrame(study_rows).to_csv(OUTPUT / "10_study_patient_summary.tsv", sep="\t", index=False)
    pd.concat(study_events).to_csv(
        OUTPUT / "11_study_hotspot_frequencies.tsv", sep="\t", index=False
    )
    pd.concat(study_genes).to_csv(
        OUTPUT / "12_study_gene_frequencies.tsv.gz", sep="\t", index=False
    )
    assay_rows = []
    for assay, part in primary.groupby("assay_class"):
        _, event_table = summarize_scope(
            part, mutations, panels, genes, assay, "assay_stratum", scope_targets
        )
        assay_rows.append(event_table)
    pd.concat(assay_rows).to_csv(OUTPUT / "13_assay_hotspot_frequencies.tsv", sep="\t", index=False)
    primary_records = mutations[
        mutations.retained_primary.eq("true") & mutations.study_id.ne("stad_tcga")
    ]
    event_carriers = (
        primary_records[primary_records.protein_event_valid.eq("true")][
            ["event_id", "global_patient_id"]
        ]
        .drop_duplicates()
        .groupby("event_id")
        .size()
    )
    assert events.event_id.map(event_carriers).fillna(0).astype(int).eq(events.n_positive).all()
    gene_carriers = (
        primary_records[["gene_symbol", "global_patient_id"]]
        .drop_duplicates()
        .groupby("gene_symbol")
        .size()
    )
    assert gene.gene_symbol.map(gene_carriers).fillna(0).astype(int).eq(gene.n_positive).all()
    for table in [gene, events, old_events]:
        assert table.n_positive.le(table.n_evaluable).all()
        assert (
            (
                table.loc[table.n_evaluable.gt(0), "frequency"]
                - table.loc[table.n_evaluable.gt(0), "n_positive"]
                / table.loc[table.n_evaluable.gt(0), "n_evaluable"]
            )
            .abs()
            .lt(1e-12)
            .all()
        )
    arid = events[events.gene_symbol.eq("ARID1A")].copy()
    arid.sort_values(["n_positive", "event_id"], ascending=[False, True]).to_csv(
        OUTPUT / "14_arid1a_event_frequencies.tsv", sep="\t", index=False
    )
    primary_records[primary_records.event_id.isin(candidate_ids)].to_csv(
        OUTPUT / "15_hotspot_source_records.tsv.gz", sep="\t", index=False
    )

    # Screen new wide-assay donors for potential old-cohort aliases using exact variants.
    old_wide = old_primary[old_primary.assay_class.isin(["WES", "WGS"])]
    new_wide = samples[
        samples.study_id.isin(NEW_STUDIES) & samples.assay_class.isin(["WES", "WGS"])
    ]
    old_keys = old_mutations.merge(
        old_wide[["study_id", "sample_id"]], on=["study_id", "sample_id"], validate="many_to_one"
    )[["global_patient_id", "genomic_event_id"]].drop_duplicates()
    new_keys = mutations.merge(
        new_wide[["study_id", "sample_id"]], on=["study_id", "sample_id"], validate="many_to_one"
    )[["global_patient_id", "genomic_event_id"]].drop_duplicates()
    common = old_keys.merge(new_keys, on="genomic_event_id", suffixes=("_old", "_new"))
    overlaps = (
        common.groupby(["global_patient_id_old", "global_patient_id_new"])
        .size()
        .reset_index(name="n_shared_exact_variants")
    )
    overlaps["n_variants_old"] = overlaps.global_patient_id_old.map(
        old_keys.groupby("global_patient_id").size()
    )
    overlaps["n_variants_new"] = overlaps.global_patient_id_new.map(
        new_keys.groupby("global_patient_id").size()
    )
    overlaps["fraction_of_smaller_set"] = overlaps.n_shared_exact_variants / overlaps[
        ["n_variants_old", "n_variants_new"]
    ].min(axis=1)
    overlaps["review_flag"] = overlaps.n_shared_exact_variants.ge(
        ALIAS_REVIEW_MIN_SHARED_VARIANTS
    ) & overlaps.fraction_of_smaller_set.ge(ALIAS_REVIEW_MIN_SMALLER_FRACTION)
    overlaps["official_same_patient_id"] = overlaps.global_patient_id_old.eq(
        overlaps.global_patient_id_new
    )
    overlaps["unresolved_review_flag"] = overlaps.review_flag & ~overlaps.official_same_patient_id
    overlaps.sort_values(["review_flag", "n_shared_exact_variants"], ascending=False).to_csv(
        OUTPUT / "16_cross_study_variant_overlap_audit.tsv", sep="\t", index=False
    )
    summary = {
        "status": "complete",
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "baseline_non_tcga_patients": baseline_patients,
        "expanded_non_tcga_patients": primary.global_patient_id.nunique(),
        "additional_patient_ids": additional_samples.global_patient_id.nunique(),
        "n_non_tcga_registered_studies": samples.loc[
            samples.study_id.ne("stad_tcga"), "study_id"
        ].nunique(),
        "n_non_tcga_primary_contributing_studies": primary.study_id.nunique(),
        "n_primary_samples": len(primary),
        "n_old_cbioportal_nonstop_hotspots": len(old_hotspots),
        "n_cbioportal_nonstop_hotspots": len(hotspots),
        "hotspot_changes": comparison.status.value_counts().to_dict(),
        "n_old_source_priority_nonstop_hotspots": int(is_hotspot(old_preferred_events).sum()),
        "n_cross_resource_annotation_labels": len(combined),
        "n_cross_resource_groups": len(groups),
        "n_COSMIC_ge1pct_groups": int(groups.cosmic_ge1pct.sum()),
        "n_cbioportal_ge1pct_groups": int(groups.cbioportal_ge1pct.sum()),
        "n_both_detected_groups": int(groups.both_detected.sum()),
        "n_both_ge1pct_groups": int(groups.both_ge1pct.sum()),
        "group_changes": old_group_comparison._merge.value_counts().to_dict(),
        "primary_patients_by_assay": primary.groupby("assay_class")
        .global_patient_id.nunique()
        .to_dict(),
        "n_negative_profiled_patients": len(
            set(primary.global_patient_id) - set(primary_records.global_patient_id)
        ),
        "n_potential_unresolved_wide_cohort_alias_pairs": int(
            overlaps.unresolved_review_flag.sum()
        ),
        "qc": "baseline_hotspot_membership_parity; direct_patient_event_and_gene_recount; all_n_over_N; source_normalization_parity_pass",
        "sequence_S4_membership_modified": False,
    }
    (OUTPUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
