# Biological logic | SNVs and indels | S0 Source preparation
# Check whether alternative protein annotations describe the same underlying COSMIC observations.
# Merge aliases only when the gene and the complete variant–patient support sets agree.
# Recount carriers from the original records and keep distinct support sets separate.

"""Audit transcript aliases and independently recount COSMIC hotspot carriers."""

from pathlib import Path
import json
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import resource
import pandas as pd

# =============================================================================
# Parameters
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[5]
ROOT = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL/05_cosmic_v104"
OUTPUT = ROOT / "02_output"
MEMORY_LIMIT_GIB = 12
os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT_GIB * 1024**3,) * 2)

records = pd.read_csv(
    ROOT / "01_input/05_included_somatic_records.tsv.gz", sep="\t", dtype=str, keep_default_na=False
)
hotspots = pd.read_csv(OUTPUT / "07_cosmic_cbioportal_hotspots.tsv", sep="\t")
patients = pd.read_csv(
    ROOT / "01_input/03_eligible_samples.tsv", sep="\t", dtype=str, keep_default_na=False
)
genes = pd.read_csv(OUTPUT / "04_cosmic_gene_ranking.tsv", sep="\t")
assert records.gene_symbol.ne("").all()
assert records.gene_symbol.eq(records.gene_symbol.str.strip()).all()

# Independently deduplicate patient/gene and patient/protein-event pairs.
gene_carriers = (
    records[["patient_id", "gene_symbol"]].drop_duplicates().groupby("gene_symbol").size()
)
event_carriers = (
    records.loc[records.event_id.ne(""), ["patient_id", "event_id"]]
    .drop_duplicates()
    .groupby("event_id")
    .size()
)
assert (
    genes.set_index("gene_symbol")
    .n_positive.sort_index()
    .equals(gene_carriers.sort_index().rename("n_positive"))
)
assert (
    hotspots.event_id.map(event_carriers)
    .fillna(0)
    .astype(int)
    .eq(hotspots.n_positive_discovery_cosmic)
    .all()
)
assert hotspots.n_evaluable_discovery_cosmic.eq(patients.patient_id.nunique()).all()

selected = records.loc[records.event_id.isin(hotspots.event_id)].copy()
assert selected.GENOMIC_MUTATION_ID.ne("").all()
selected["genomic_variant_id"] = selected.GENOMIC_MUTATION_ID
variant_carrier_rows = []
selected_variants = set(selected.GENOMIC_MUTATION_ID)
variant_all = records.loc[records.GENOMIC_MUTATION_ID.isin(selected_variants)]
for (gene, variant), group in variant_all.groupby(["gene_symbol", "GENOMIC_MUTATION_ID"]):
    explicit = selected.loc[
        selected.gene_symbol.eq(gene) & selected.GENOMIC_MUTATION_ID.eq(variant)
    ]
    variant_carrier_rows.append(
        {
            "gene_symbol": gene,
            "GENOMIC_MUTATION_ID": variant,
            "n_all_somatic_variant_patients": group.patient_id.nunique(),
            "n_hotspot_annotation_patients": explicit.patient_id.nunique(),
            "n_patients_without_hotspot_annotation": len(
                set(group.patient_id) - set(explicit.patient_id)
            ),
            "n_unknown_protein_records": int(group.protein_event_valid.ne("True").sum()),
        }
    )
pd.DataFrame(variant_carrier_rows).to_csv(
    OUTPUT / "18_variant_vs_protein_carrier_audit.tsv", sep="\t", index=False
)
source_columns = [
    "event_id",
    "gene_symbol",
    "protein_change",
    "TRANSCRIPT_ACCESSION",
    "HGVSP",
    "HGVSC",
    "GENOMIC_MUTATION_ID",
    "CHROMOSOME",
    "GENOME_START",
    "GENOME_STOP",
    "GENOMIC_WT_ALLELE",
    "GENOMIC_MUT_ALLELE",
]
selected[source_columns].drop_duplicates().to_csv(
    OUTPUT / "12_hotspot_variant_transcript_map.tsv", sep="\t", index=False
)

# Merge only annotations with identical genomic-variant sets AND identical
# patient-by-variant carriers. Equal frequency alone never establishes identity.
signatures = {}
for event, group in selected.groupby("event_id"):
    signatures[event] = (
        group.gene_symbol.iloc[0],
        frozenset(zip(group.patient_id, group.genomic_variant_id)),
    )
signature_members = {}
for event, signature in signatures.items():
    signature_members.setdefault(signature, []).append(event)
aliases = []
groups = []
for signature, members in signature_members.items():
    members = sorted(members)
    existing = hotspots.loc[
        hotspots.event_id.isin(members) & hotspots.discovery_support.isin(["cBioPortal", "both"]),
        "event_id",
    ].tolist()
    representative = sorted(existing)[0] if existing else members[0]
    group_id = (
        "COSMIC_variant_set:"
        + signature[0]
        + ":"
        + ",".join(sorted({variant for _, variant in signature[1]}))
    )
    # Label only; the representative does not imply canonical transcript status.
    groups.append(
        {
            "identity_group_id": group_id,
            "representative_label": representative,
            "gene_symbol": signature[0],
            "n_protein_annotations": len(members),
            "n_genomic_variants": len({variant for _, variant in signature[1]}),
            "n_positive_COSMIC": len({patient for patient, _ in signature[1]}),
            "n_evaluable_COSMIC": patients.patient_id.nunique(),
            "representative_rule": "cBioPortal_supported_label_then_lexical_label_only",
        }
    )
    for member in members:
        aliases.append(
            {
                "event_id": member,
                "identity_group_id": group_id,
                "representative_label": representative,
                "n_protein_annotations": len(members),
                "identity_rule": "identical_gene_and_COSV_patient_carrier_set",
            }
        )
# cBioPortal-only records with no COSMIC observations stay as their own events.
for event in hotspots.loc[~hotspots.event_id.isin(signatures), "event_id"]:
    aliases.append(
        {
            "event_id": event,
            "identity_group_id": "cBioPortal_protein:" + event,
            "representative_label": event,
            "n_protein_annotations": 1,
            "identity_rule": "no_COSMIC_record_original_cBioPortal_event_retained",
        }
    )
alias = pd.DataFrame(aliases).merge(
    hotspots[["event_id", "discovery_support", "mutation_type"]],
    on="event_id",
    validate="one_to_one",
)
assert set(alias.event_id) == set(hotspots.event_id)
alias.to_csv(OUTPUT / "13_hotspot_isoform_alias_audit.tsv", sep="\t", index=False)
pd.DataFrame(groups).to_csv(OUTPUT / "14_COSMIC_variant_set_groups.tsv", sep="\t", index=False)

# A group is a display/audit unit; retain every underlying protein annotation.
# Select its existing cBioPortal hotspot label when available, then the label
# with the strongest cBioPortal frequency. No reference transcript is invented.
annotated = alias.merge(
    hotspots.drop(columns=["discovery_support", "mutation_type"]),
    on="event_id",
    validate="one_to_one",
)
annotated["cbio_frequency_numeric"] = pd.to_numeric(
    annotated.frequency_discovery_cbioportal, errors="coerce"
).fillna(-1)
grouped = (
    annotated.sort_values(
        ["identity_group_id", "cbio_frequency_numeric", "event_id"], ascending=[True, False, True]
    )
    .drop_duplicates("identity_group_id")
    .copy()
)
grouped["display_label"] = grouped.event_id
grouped["group_discovery_support"] = grouped.discovery_support
old = pd.read_csv(ROOT.parent / "02_output/09_cosmic_cbioportal_hotspots.tsv", sep="\t")
old_group_ids = set(alias.loc[alias.event_id.isin(old.event_id), "identity_group_id"])
grouped["change_vs_previous_68"] = grouped.identity_group_id.map(
    lambda x: "retained" if x in old_group_ids else "added"
)
grouped.to_csv(OUTPUT / "17_nonredundant_hotspot_groups.tsv", sep="\t", index=False)

# The same COSV may link partially overlapping annotation sets; report these
# separately instead of silently introducing a transitive merge.
cross = (
    selected[["gene_symbol", "genomic_variant_id", "event_id"]]
    .drop_duplicates()
    .merge(alias[["event_id", "identity_group_id"]], on="event_id", validate="many_to_one")
)
multi = cross.groupby(["gene_symbol", "genomic_variant_id"]).identity_group_id.nunique()
multi = multi.loc[multi.gt(1)].reset_index(name="n_identity_groups")
cross.merge(multi, on=["gene_symbol", "genomic_variant_id"]).to_csv(
    OUTPUT / "15_partial_variant_overlap_audit.tsv", sep="\t", index=False
)

# Source strata of the COSMIC hotspot annotations: TCGA retained by policy.
selected["is_TCGA"] = selected.SAMPLE_NAME.str.contains(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", regex=True)
strata = (
    selected.groupby(["event_id", "is_TCGA"])
    .patient_id.nunique()
    .unstack(fill_value=0)
    .rename(columns={False: "n_non_TCGA", True: "n_TCGA"})
    .reset_index()
)
strata.to_csv(OUTPUT / "16_COSMIC_hotspot_TCGA_support.tsv", sep="\t", index=False)
audit = {
    "status": "complete",
    "patient_gene_recount": "pass",
    "patient_event_recount": "pass",
    "n_annotation_events": len(hotspots),
    "n_identical_carrier_variant_groups": alias.identity_group_id.nunique(),
    "n_redundant_isoform_labels": len(alias) - alias.identity_group_id.nunique(),
    "n_COSMIC_hotspot_groups": int(grouped.group_discovery_support.isin(["COSMIC", "both"]).sum()),
    "group_source_support": grouped.group_discovery_support.value_counts().to_dict(),
    "group_mutation_types": grouped.mutation_type.value_counts().to_dict(),
    "group_change_vs_previous_68": grouped.change_vs_previous_68.value_counts().to_dict(),
    "n_partially_overlapping_COSV": len(multi),
    "identity_scope": "same COSV and patient-carrier set; representative label is not a selected reference transcript",
    "n_empty_gene_symbols": int(records.gene_symbol.eq("").sum()),
    "selected_gene_counts": genes.loc[
        genes.gene_symbol.isin(["TP53", "TTN", "SYNE1"]),
        ["gene_symbol", "n_positive", "n_evaluable", "frequency"],
    ].to_dict("records"),
}
(ROOT / "00_qc/identity_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
print(json.dumps(audit, indent=2))
