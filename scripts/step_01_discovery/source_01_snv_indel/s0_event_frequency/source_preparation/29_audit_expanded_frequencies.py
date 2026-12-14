# Biological logic | SNVs and indels | S0 Source preparation
# Independently check the expanded denominator against patient and panel records and reconcile
# normalized variants with source HGVS.
# Repeated donor aliases must not increase the carrier count.
# A discrepancy warrants review before using the hotspot table for discovery.

"""Independently verify hotspot denominators, source HGVS and donor aliases."""

from pathlib import Path
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import importlib.util
import json
import pandas as pd

# =============================================================================
# Parameters
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[5]
BRANCH = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL"
ROOT = BRANCH / "08_cbioportal_expansion"
INPUT, OUTPUT = ROOT / "01_input", ROOT / "02_output"
QC = ROOT / "03_qc"
MIN_FREQUENCY = 0.01
QC.mkdir(parents=True, exist_ok=True)

samples = pd.read_csv(INPUT / "01_sample_manifest.tsv", sep="\t", dtype=str, keep_default_na=False)
records = pd.read_csv(
    INPUT / "02_mutation_records.tsv.gz", sep="\t", dtype=str, keep_default_na=False
)
panels = pd.read_csv(INPUT / "03_panel_genes.tsv", sep="\t", dtype=str)
events = pd.read_csv(OUTPUT / "03_nonstop_hotspots.tsv", sep="\t")
groups = pd.read_csv(OUTPUT / "07_cross_resource_hotspot_groups.tsv", sep="\t")
assert groups.identity_group_id.is_unique
primary = samples[samples.retained_primary.eq("true") & samples.study_id.ne("stad_tcga")]
observed = records.drop(columns="retained_primary").merge(
    primary[["study_id", "sample_id"]], on=["study_id", "sample_id"], validate="many_to_one"
)
assert not primary.global_patient_id.str.startswith("stad_tcga:").any()
assert primary.groupby("global_patient_id").study_id.nunique().eq(1).all()
wide_patients = set(primary.loc[primary.assay_class.isin(["WES", "WGS"]), "global_patient_id"])
tested_panel_patient_gene = (
    primary[primary.assay_class.eq("TARGETED_HYBRID_CAPTURE")][["global_patient_id", "panel_id"]]
    .drop_duplicates()
    .merge(panels[["panel_id", "gene_symbol"]], on="panel_id", validate="many_to_many")
)
checks = []
for event in events.itertuples(index=False):
    tested = wide_patients | set(
        tested_panel_patient_gene.loc[
            tested_panel_patient_gene.gene_symbol.eq(event.gene_symbol), "global_patient_id"
        ]
    )
    carriers = set(
        observed.loc[
            observed.event_id.eq(event.event_id) & observed.protein_event_valid.eq("true"),
            "global_patient_id",
        ]
    )
    assert carriers <= tested
    assert (len(carriers), len(tested)) == (event.n_positive, event.n_evaluable)
    assert abs(len(carriers) / len(tested) - event.frequency) < 1e-12
    checks.append(
        {
            "event_id": event.event_id,
            "n_positive": len(carriers),
            "n_evaluable": len(tested),
            "frequency": len(carriers) / len(tested),
            "status": "pass",
        }
    )
pd.DataFrame(checks).to_csv(QC / "independent_hotspot_n_over_N.tsv", sep="\t", index=False)

spec = importlib.util.spec_from_file_location(
    "preparation", Path(__file__).with_name("27_prepare_cbioportal_expansion.py")
)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
hgvs = pd.read_csv(INPUT / "07_new_source_hgvs.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
for column in ["HGVSp", "HGVSp_Short"]:
    mapping = {value: module.canonical_protein_change(value) for value in hgvs[column].unique()}
    hgvs[column + "_canonical"] = hgvs[column].map(lambda x: mapping[x][0])
    hgvs[column + "_explicit"] = hgvs[column].map(lambda x: mapping[x][1])
comparable = hgvs.HGVSp_explicit & hgvs.HGVSp_Short_explicit
mismatch = comparable & hgvs.HGVSp_canonical.ne(hgvs.HGVSp_Short_canonical)
hgvs[mismatch | hgvs.Transcript_ID.eq("")].to_csv(
    QC / "source_annotation_review.tsv", sep="\t", index=False
)
assert not mismatch.any(), "Resolve source short/long HGVS disagreements before final frequencies"
new_records = records[records.study_id.isin(module.STUDIES)]
joined = new_records.merge(
    hgvs,
    on=["study_id", "source_file", "source_record_number"],
    suffixes=("_normalized", "_source"),
    validate="one_to_one",
)
assert len(joined) == len(new_records)
assert joined.raw_transcript_id.eq(joined.Transcript_ID).all()
assert joined.event_id_normalized.eq(joined.event_id_source).all()

crosswalk = pd.read_csv(
    ROOT / "01_input/reference_data/pcawg_oncosg_official_patient_crosswalk.tsv", sep="\t"
)
overlap = crosswalk[crosswalk.overlap_existing_oncosg]
pcawg = samples[samples.study_id.eq("pancan_pcawg_2020")].set_index("patient_id")
assert overlap.patientId.map(pcawg.global_patient_id).eq(overlap.global_patient_id).all()
assert overlap.patientId.map(pcawg.retained_primary).eq("false").all()
assert set(overlap.global_patient_id) <= set(
    primary.loc[primary.study_id.eq("stad_oncosg_2018"), "global_patient_id"]
)
new_only = crosswalk[~crosswalk.overlap_existing_oncosg]
assert new_only.patientId.map(pcawg.retained_primary).eq("true").all()
assert (groups.cbioportal_ge1pct | groups.cosmic_ge1pct).all()
assert groups.both_detected.eq(
    groups.n_positive_cbioportal.gt(0) & groups.n_positive_cosmic.gt(0)
).all()
assert groups.both_ge1pct.eq(
    groups.frequency_cbioportal.ge(MIN_FREQUENCY) & groups.frequency_cosmic.ge(MIN_FREQUENCY)
).all()
annotations = pd.read_csv(OUTPUT / "06_cross_resource_annotation_frequencies.tsv", sep="\t")
cosmic_records = pd.read_csv(
    BRANCH / "05_cosmic_v104/01_input/05_included_somatic_records.tsv.gz",
    sep="\t",
    dtype=str,
    keep_default_na=False,
    usecols=["event_id", "gene_symbol", "patient_id", "GENOMIC_MUTATION_ID"],
)
cosmic_selected = cosmic_records[cosmic_records.event_id.isin(annotations.event_id)]
carrier_signatures = {
    event: frozenset(zip(part.patient_id, part.GENOMIC_MUTATION_ID))
    for event, part in cosmic_selected.groupby("event_id")
}
for group_id, part in annotations.groupby("identity_group_id"):
    if group_id.startswith("COSMIC_variant_set:"):
        signatures = {carrier_signatures[event] for event in part.event_id}
        assert len(signatures) == 1, (
            "Distinct COSV/patient signatures cannot share one display group"
        )
        carriers = next(iter(signatures))
        assert part.n_positive_cosmic.eq(len({patient for patient, _ in carriers})).all()
    else:
        assert len(part) == 1 and part.n_positive_cosmic.eq(0).all()
qc = {
    "status": "pass",
    "n_hotspots_independently_recounted": len(checks),
    "n_source_records_hgvs_checked": len(hgvs),
    "n_comparable_long_short_HGVS": int(comparable.sum()),
    "n_HGVS_disagreements": int(mismatch.sum()),
    "n_missing_source_transcript": int(hgvs.Transcript_ID.eq("").sum()),
    "n_official_pcawg_oncosg_aliases": len(overlap),
    "n_pcawg_additional_patients": len(new_only),
    "source_transcript_preserved": True,
    "source_event_preserved": True,
    "panel_denominator_recount": "pass",
    "donor_deduplication": "pass",
    "cross_resource_tiers": "pass",
    "COSMIC_group_carrier_equivalence": "pass",
    "S4_sequence_membership_modified": False,
}
(QC / "audit_summary.json").write_text(json.dumps(qc, indent=2) + "\n")
print(json.dumps(qc, indent=2))
