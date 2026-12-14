# Biological logic | SNVs and indels | S0 Source preparation
# Count a patient once per gene or protein change.
# For each gene, restrict the denominator to patients with assay coverage of that gene, including
# eligible panel-negative cases.
# Keep validation frequencies separate from discovery and distinguish lack of
# coverage from zero carriers.

"""Assay-aware recurrence calculations shared by COSMIC and expanded cBioPortal preparation."""

import pandas as pd

# Parameters
SHARED_FREQUENCY = 0.01
PRIORITY_FREQUENCY = 0.10
VALIDATION_REPORT_FREQUENCY = 0.01
SUPPORTED_ASSAYS = {"WES", "WGS", "TARGETED_HYBRID_CAPTURE"}
FREQUENCY_BASIS = "assay_design_coding_coverage_without_per_locus_callability"


def read_table(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def build_discovery_validation(
    cbio_discovery, cosmic_discovery, tcga_validation, min_frequency=0.01
):
    """Select non-stop-gain events from discovery sources, then annotate TCGA."""
    keys = ["event_id", "gene_symbol", "protein_change"]
    measurements = ["n_positive", "n_evaluable", "frequency"]
    for table in [cbio_discovery, cosmic_discovery, tcga_validation]:
        assert not table["event_id"].duplicated().any()
    cbio = cbio_discovery[keys + measurements].rename(
        columns={column: column + "_discovery_cbioportal" for column in measurements}
    )
    cosmic = cosmic_discovery[keys + measurements].rename(
        columns={column: column + "_discovery_cosmic" for column in measurements}
    )
    discovered = cbio.merge(cosmic, on=keys, how="outer", validate="one_to_one")
    cbio_pass = discovered["frequency_discovery_cbioportal"].ge(min_frequency)
    cosmic_pass = discovered["frequency_discovery_cosmic"].ge(min_frequency)
    discovered["stop_gain"] = discovered["protein_change"].str.fullmatch(r"p\.[A-Z][0-9]+\*")
    discovered["discovery_support"] = "both"
    discovered.loc[cbio_pass & ~cosmic_pass, "discovery_support"] = "cBioPortal"
    discovered.loc[cosmic_pass & ~cbio_pass, "discovery_support"] = "COSMIC"
    discovered = discovered.loc[(cbio_pass | cosmic_pass) & ~discovered["stop_gain"]].copy()
    validation = tcga_validation[keys + measurements].rename(
        columns={column: column + "_validation_tcga" for column in measurements}
    )
    discovered = discovered.merge(validation, on=keys, how="left", validate="one_to_one")
    discovered["validation_status"] = "not_evaluable"
    evaluable = discovered["n_evaluable_validation_tcga"].gt(0)
    discovered.loc[
        evaluable & discovered["n_positive_validation_tcga"].eq(0), "validation_status"
    ] = "not_detected"
    discovered.loc[
        evaluable & discovered["n_positive_validation_tcga"].gt(0), "validation_status"
    ] = "detected"
    discovered["validation_ge1pct"] = evaluable & discovered["frequency_validation_tcga"].ge(
        VALIDATION_REPORT_FREQUENCY
    )
    return discovered


def summarize_scope(samples, mutations, panels, genes, scope_id, scope_type, event_targets=None):
    """Count patients, retaining negative profiled patients and gene-specific coverage."""
    unknown = set(samples["assay_class"]) - SUPPORTED_ASSAYS
    if unknown:
        raise ValueError(f"Assay needs an explicit coverage model before use: {sorted(unknown)}")
    sample_keys = samples[["study_id", "sample_id", "global_patient_id"]].drop_duplicates()
    assert not sample_keys.duplicated(["study_id", "sample_id"]).any()
    observed = mutations.merge(
        sample_keys,
        on=["study_id", "sample_id", "global_patient_id"],
        how="inner",
        validate="many_to_one",
    )
    wide = set(samples.loc[samples["assay_class"].isin(["WES", "WGS"]), "global_patient_id"])
    targeted = samples.loc[samples["assay_class"].eq("TARGETED_HYBRID_CAPTURE")]
    panel_patients = targeted.groupby("panel_id")["global_patient_id"].agg(set).to_dict()
    missing = set(panel_patients) - set(panels["panel_id"])
    if missing:
        raise ValueError(f"Missing panel coverage: {sorted(missing)}")
    assert panels["coverage_scope"].eq("full_coding_genes").all()
    gene_panels = panels.groupby("gene_symbol")["panel_id"].agg(set).to_dict()
    carriers = observed.groupby("gene_symbol")["global_patient_id"].agg(set).to_dict()
    gene_rows = []
    for gene in genes:
        tested = set(wide)
        for panel_id in gene_panels.get(gene, set()):
            tested.update(panel_patients.get(panel_id, set()))
        positive = carriers.get(gene, set())
        if not positive.issubset(tested):
            raise ValueError(f"Carrier outside tested gene coverage: {scope_id}, {gene}")
        gene_rows.append((gene, len(positive), len(tested)))
    gene_table = pd.DataFrame(gene_rows, columns=["gene_symbol", "n_positive", "n_evaluable"])
    event_observed = observed.loc[observed["protein_event_valid"].eq("true")]
    event_counts = event_observed.groupby("event_id")["global_patient_id"].nunique()
    if event_targets is None:
        event_targets = event_observed[
            ["event_id", "gene_symbol", "protein_change"]
        ].drop_duplicates()
    assert not event_targets["event_id"].duplicated().any()
    event_table = event_targets.merge(
        gene_table[["gene_symbol", "n_evaluable"]],
        on="gene_symbol",
        how="left",
        validate="many_to_one",
    )
    assert event_table["n_evaluable"].notna().all()
    event_table["n_positive"] = event_table["event_id"].map(event_counts).fillna(0).astype(int)
    for table, level in [(gene_table, "gene"), (event_table, "exact_protein_change")]:
        table.insert(0, "source_id", "Mutation")
        table.insert(0, "database_id", "cBioPortal")
        table.insert(0, "scope_type", scope_type)
        table.insert(0, "cohort_id", scope_id)
        table["frequency"] = table["n_positive"].div(
            table["n_evaluable"].where(table["n_evaluable"].gt(0))
        )
        table["frequency_level"] = level
        table["counting_unit"] = "patient"
        table["deduplication_unit"] = "global_patient_id"
        table["denominator_definition"] = FREQUENCY_BASIS
        table["evaluation_status"] = (
            table["n_evaluable"].gt(0).map({True: "evaluable", False: "not_assayed"})
        )
        table["n_evaluable_without_event"] = table["n_evaluable"] - table["n_positive"]
        table["shared_ge1_percent"] = table["frequency"].ge(SHARED_FREQUENCY)
        table["priority_ge10_percent"] = table["frequency"].ge(PRIORITY_FREQUENCY)
        assert table["n_positive"].le(table["n_evaluable"]).all()
    return gene_table, event_table
