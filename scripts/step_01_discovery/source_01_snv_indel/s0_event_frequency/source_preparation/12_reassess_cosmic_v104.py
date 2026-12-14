# Biological logic | SNVs and indels | S0 Source preparation
# Use all eligible COSMIC patients as the reference population.
# Count distinct carriers of each gene and normalized protein change, then evaluate
# non-stop-gain recurrence at 1%.
# Compare against cBioPortal discovery and validation estimates without pooling their
# denominators.

"""Reassess mutation recurrence using clinical COSMIC v104 WES/WGS patients."""

from pathlib import Path
from datetime import datetime, timezone
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import importlib.util
import json
import re
import resource
import time
import numpy as np
import pandas as pd
from Bio.Data.IUPACData import protein_letters_3to1

# =============================================================================
# Parameters
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[5]
BRANCH_ROOT = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL"
ROOT = BRANCH_ROOT / "05_cosmic_v104"
OUTPUT = ROOT / "02_output"
HGNC_FILE = PROJECT_ROOT / "data/raw/02_cBioPortal/01_input/reference_data/hgnc_complete_set.txt"
MIN_FREQUENCY = 0.01
MEMORY_LIMIT_GIB = 12
INCLUDED_STATUS = {"Confirmed somatic variant", "Reported in another cancer sample as somatic"}
CODING_CLASSES = {
    "missense",
    "inframe_deletion",
    "inframe_insertion",
    "frameshift",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "core_splice_site",
}


# Same explicit-HGVS grammar as the accepted cBioPortal preparation script.
def canonical_protein_change(value):
    value = value.strip()
    if ":p." in value:
        value = "p." + value.rsplit(":p.", 1)[1]
    if value.startswith("p.(") and value.endswith(")"):
        value = "p." + value[3:-1]
    aa = {**protein_letters_3to1, "Ter": "*"}
    value = re.sub("|".join(aa), lambda match: aa[match.group()], value)
    residue = r"[ACDEFGHIKLMNPQRSTVWY*]"
    point = residue + r"[1-9][0-9]*"
    patterns = [
        point + residue,
        point + residue + r"fs\*[1-9][0-9]*",
        point + r"(?:_" + point + r")?del(?:ins[ACDEFGHIKLMNPQRSTVWY*]+)?",
        point + r"(?:_" + point + r")?dup",
        point + "_" + point + r"ins[ACDEFGHIKLMNPQRSTVWY*]+",
        point + residue + r"ext\*[1-9][0-9]*",
    ]
    return value, bool(value.startswith("p.") and any(re.fullmatch(p, value[2:]) for p in patterns))


started = time.monotonic()
os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT_GIB * 1024**3,) * 2)
OUTPUT.mkdir(parents=True, exist_ok=True)
assert json.loads((ROOT / "00_qc/ingestion_qc.json").read_text())["status"] == "complete"
samples = pd.read_csv(
    ROOT / "01_input/03_eligible_samples.tsv", sep="\t", dtype=str, keep_default_na=False
)
raw = pd.read_csv(
    ROOT / "01_input/04_gc_gejc_genome_screen_records.tsv.gz",
    sep="\t",
    dtype=str,
    keep_default_na=False,
)
assert samples.COSMIC_SAMPLE_ID.is_unique and samples.patient_id.ne("").all()
samples["tcga_patient_id"] = samples.SAMPLE_NAME.str.extract(
    r"(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})(?:-|$)", expand=False
).fillna("")
tcga = samples.loc[samples.tcga_patient_id.ne("")]
assert tcga.groupby("tcga_patient_id").patient_id.nunique().max() <= 1
denominator = samples.patient_id.nunique()
raw = raw.merge(
    samples[["COSMIC_SAMPLE_ID", "patient_id", "cohort", "assay_class"]],
    on="COSMIC_SAMPLE_ID",
    how="left",
    validate="many_to_one",
)
raw["eligible_patient"] = raw.patient_id.notna()
raw["somatic_included"] = raw.MUTATION_SOMATIC_STATUS.isin(INCLUDED_STATUS)
raw["consequence_class"] = "other"
for term, label in [
    ("synonymous_variant", "synonymous"),
    ("3_prime_utr_variant", "three_prime_UTR"),
    ("5_prime_utr_variant", "five_prime_UTR"),
    ("intron_variant", "intron"),
    ("missense_variant", "missense"),
    ("inframe_deletion", "inframe_deletion"),
    ("inframe_insertion", "inframe_insertion"),
    ("frameshift_variant", "frameshift"),
    ("stop_gained", "stop_gained"),
    ("stop_lost", "stop_lost"),
    ("start_lost", "start_lost"),
]:
    mask = raw.MUTATION_DESCRIPTION.str.contains(term, regex=False)
    if label == "frameshift":
        mask = mask | raw.MUTATION_AA.str.contains("fs", regex=False)
    raw.loc[mask, "consequence_class"] = label
raw.loc[
    raw.MUTATION_DESCRIPTION.str.contains("splice_acceptor_variant|splice_donor_variant"),
    "consequence_class",
] = "core_splice_site"
raw["valid_variant_identity"] = (
    raw.GENOMIC_MUTATION_ID.ne("")
    | raw.HGVSG.ne("")
    | (
        raw.CHROMOSOME.ne("")
        & raw.GENOME_START.ne("")
        & raw.GENOME_STOP.ne("")
        & (raw.GENOMIC_WT_ALLELE.ne("") | raw.GENOMIC_MUT_ALLELE.ne(""))
    )
)
raw["included_gene_record"] = (
    raw.eligible_patient
    & raw.somatic_included
    & raw.valid_variant_identity
    & raw.consequence_class.isin(CODING_CLASSES)
)
raw.groupby(
    [
        "eligible_patient",
        "MUTATION_SOMATIC_STATUS",
        "consequence_class",
        "valid_variant_identity",
        "included_gene_record",
    ],
    dropna=False,
).size().reset_index(name="n_records").to_csv(
    OUTPUT / "01_record_filter_audit.tsv", sep="\t", index=False
)
records = raw.loc[raw.included_gene_record].copy()
del raw

hgnc = pd.read_csv(HGNC_FILE, sep="\t", dtype=str, keep_default_na=False)
approved = hgnc.loc[hgnc.status.eq("Approved")]
assert approved.symbol.is_unique
alias_rows = pd.concat(
    [
        approved[["symbol", col]]
        .rename(columns={col: "alias"})
        .assign(alias=lambda d: d.alias.str.split("|"))
        .explode("alias")
        for col in ["prev_symbol", "alias_symbol"]
    ],
    ignore_index=True,
).drop_duplicates()
alias_rows = alias_rows.loc[alias_rows.alias.ne("") & ~alias_rows.alias.duplicated(keep=False)]
alias_map = alias_rows.set_index("alias").symbol.to_dict()
approved_symbols = set(approved.symbol)
symbol_map = {
    symbol: (symbol if symbol in approved_symbols else alias_map.get(symbol, symbol))
    for symbol in records.GENE_SYMBOL.unique()
}
records["gene_symbol"] = records.GENE_SYMBOL.map(symbol_map)
pd.DataFrame(
    {"source_gene_symbol": list(symbol_map), "gene_symbol": list(symbol_map.values())}
).to_csv(OUTPUT / "02_gene_symbol_mapping.tsv", sep="\t", index=False)

changes = {x: canonical_protein_change(x) for x in set(records.MUTATION_AA) | set(records.HGVSP)}
records["protein_change"] = records.MUTATION_AA.map(lambda x: changes[x][0])
valid_aa = records.MUTATION_AA.map(lambda x: changes[x][1])
valid_hgvsp = records.HGVSP.map(lambda x: changes[x][1])
records["protein_annotation_source"] = "MUTATION_AA"
records.loc[~valid_aa & valid_hgvsp, "protein_change"] = records.loc[
    ~valid_aa & valid_hgvsp, "HGVSP"
].map(lambda x: changes[x][0])
records.loc[~valid_aa & valid_hgvsp, "protein_annotation_source"] = "HGVSP_explicit_fallback"
records["protein_event_valid"] = (valid_aa | valid_hgvsp) & records.consequence_class.ne(
    "core_splice_site"
)
records["event_id"] = (records.gene_symbol + " " + records.protein_change).where(
    records.protein_event_valid, ""
)
records["protein_annotation_disagreement"] = (
    valid_aa
    & valid_hgvsp
    & records.MUTATION_AA.map(lambda x: changes[x][0]).ne(
        records.HGVSP.map(lambda x: changes[x][0])
    )
)
records.loc[records.protein_annotation_disagreement].to_csv(
    OUTPUT / "03_protein_annotation_disagreements.tsv.gz", sep="\t", index=False
)
records.to_csv(ROOT / "01_input/05_included_somatic_records.tsv.gz", sep="\t", index=False)

gene_counts = records.groupby("gene_symbol").patient_id.nunique()
sample_counts = records.groupby("gene_symbol").COSMIC_SAMPLE_ID.nunique()
genes = gene_counts.rename("n_positive").reset_index()
genes["n_positive_samples"] = genes.gene_symbol.map(sample_counts)
genes["n_evaluable"] = denominator
genes["frequency"] = genes.n_positive / denominator
genes["frequency_level"] = "gene"
genes["counting_unit"] = "patient"
genes["source_database"] = "COSMIC_v104_GenomeScreens_GRCh38"
genes.sort_values(["frequency", "gene_symbol"], ascending=[False, True]).to_csv(
    OUTPUT / "04_cosmic_gene_ranking.tsv", sep="\t", index=False
)
valid = records.loc[records.protein_event_valid]
events = valid.groupby(["event_id", "gene_symbol", "protein_change"], as_index=False).agg(
    n_positive=("patient_id", "nunique"), n_positive_samples=("COSMIC_SAMPLE_ID", "nunique")
)
events["n_evaluable"] = denominator
events["frequency"] = events.n_positive / denominator
events["stop_gain"] = events.protein_change.str.fullmatch(r"p\.[A-Z][0-9]+\*")
events["frequency_level"] = "exact_protein_change"
events["counting_unit"] = "patient"
events["mutation_type"] = np.select(
    [
        events.protein_change.str.contains("fs", regex=False),
        events.protein_change.str.fullmatch(r"p\.[A-Z][0-9]+[A-Z]"),
    ],
    ["frameshift", "missense"],
    default="other_nonstop",
)
events["source_database"] = "COSMIC_v104_GenomeScreens_GRCh38"
events.sort_values(["frequency", "event_id"], ascending=[False, True]).to_csv(
    OUTPUT / "05_cosmic_event_frequency.tsv.gz", sep="\t", index=False
)
cosmic_hotspots = events.loc[events.frequency.ge(MIN_FREQUENCY) & ~events.stop_gain].copy()
cosmic_hotspots.to_csv(OUTPUT / "06_cosmic_nonstop_hotspots.tsv", sep="\t", index=False)

# Reuse the accepted cBioPortal patient/assay logic, including true zero carriers.
spec = importlib.util.spec_from_file_location(
    "assay_frequency",
    Path(__file__).with_name("02_compute_assay_aware_frequencies.py"),
)
cbio_module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cbio_module)
cbio_samples = cbio_module.read_table(BRANCH_ROOT / "01_input/01_sample_manifest.tsv")
cbio_records = cbio_module.read_table(BRANCH_ROOT / "01_input/02_mutation_records.tsv")
panels = cbio_module.read_table(BRANCH_ROOT / "01_input/03_panel_genes.tsv")
cbio_primary = cbio_samples.loc[cbio_samples.retained_primary.eq("true")]
cbio_discovery = cbio_primary.loc[cbio_primary.study_id.ne("stad_tcga")]
cbio_tcga = cbio_primary.loc[cbio_primary.study_id.eq("stad_tcga")]
previous = pd.read_csv(BRANCH_ROOT / "02_output/09_cosmic_cbioportal_hotspots.tsv", sep="\t")
existing_cbio = pd.read_csv(
    BRANCH_ROOT / "02_output/05_cbioportal_pooled_hotspots_ge1pct.tsv", sep="\t"
)
keys = ["event_id", "gene_symbol", "protein_change"]
targets = pd.concat(
    [cosmic_hotspots[keys], existing_cbio[keys], previous[keys]], ignore_index=True
).drop_duplicates()
assert targets.event_id.is_unique
_, cbio = cbio_module.summarize_scope(
    cbio_discovery,
    cbio_records,
    panels,
    sorted(set(targets.gene_symbol)),
    "cBioPortal_discovery_no_TCGA",
    "discovery",
    targets,
)
_, validation = cbio_module.summarize_scope(
    cbio_tcga,
    cbio_records,
    panels,
    sorted(set(targets.gene_symbol)),
    "TCGA_validation",
    "validation",
    targets,
)
cosmic = targets.merge(events[keys + ["n_positive"]], on=keys, how="left", validate="one_to_one")
cosmic["n_positive"] = cosmic.n_positive.fillna(0).astype(int)
cosmic["n_evaluable"] = denominator
cosmic["frequency"] = cosmic.n_positive / denominator
union = cbio_module.build_discovery_validation(cbio, cosmic, validation, MIN_FREQUENCY)
union["cosmic_unit"] = "patient"
union["cbioportal_unit"] = "patient"
union["cosmic_product"] = "GenomeScreens_v104_GRCh38"
union["source_id"] = "Mutation"
union["mutation_type"] = np.select(
    [
        union.protein_change.str.contains("fs", regex=False),
        union.protein_change.str.fullmatch(r"p\.[A-Z][0-9]+[A-Z]"),
    ],
    ["frameshift", "missense"],
    default="other_nonstop",
)
union["max_discovery_frequency"] = union[
    ["frequency_discovery_cbioportal", "frequency_discovery_cosmic"]
].max(axis=1)
union = union.sort_values(["max_discovery_frequency", "event_id"], ascending=[False, True])
union.to_csv(OUTPUT / "07_cosmic_cbioportal_hotspots.tsv", sep="\t", index=False)

comparison = targets.merge(
    previous[
        [
            "event_id",
            "frequency_discovery_cosmic",
            "n_positive_discovery_cosmic",
            "n_evaluable_discovery_cosmic",
        ]
    ],
    on="event_id",
    how="left",
    validate="one_to_one",
)
comparison = comparison.rename(
    columns={
        c: c + "_v102_CGC"
        for c in [
            "frequency_discovery_cosmic",
            "n_positive_discovery_cosmic",
            "n_evaluable_discovery_cosmic",
        ]
    }
)
comparison = comparison.merge(
    cosmic.drop(columns=["gene_symbol", "protein_change"]).rename(
        columns={c: c + "_v104_genome" for c in ["n_positive", "n_evaluable", "frequency"]}
    ),
    on="event_id",
    validate="one_to_one",
)
comparison["previous_discovery"] = comparison.event_id.isin(previous.event_id)
comparison["current_discovery"] = comparison.event_id.isin(union.event_id)
comparison["change"] = np.select(
    [
        comparison.previous_discovery & comparison.current_discovery,
        ~comparison.previous_discovery & comparison.current_discovery,
        comparison.previous_discovery & ~comparison.current_discovery,
    ],
    ["retained", "added", "removed"],
    default="not_selected",
)
comparison.to_csv(OUTPUT / "08_hotspot_change_audit.tsv", sep="\t", index=False)
old_attrition = pd.read_csv(
    BRANCH_ROOT / "04_sequence_pipeline/05_review/01_target_attrition.tsv", sep="\t"
)
sequence = (
    union.merge(old_attrition, on="event_id", how="left")
    if "event_id" in old_attrition
    else union.merge(old_attrition, left_on="event_id", right_on="target_event_id", how="left")
)
sequence["sequence_status"] = np.where(
    sequence.event_id.isin(previous.event_id),
    "existing_sequence_result_requires_frequency_alignment",
    "new_target_requires_sequence_reconstruction",
)
sequence.to_csv(OUTPUT / "09_sequence_reassessment.tsv", sep="\t", index=False)

# Keep patients lacking a retained mutation in the denominator and expose them.
patients = samples.groupby(["patient_id", "cohort"], as_index=False).agg(
    n_samples=("COSMIC_SAMPLE_ID", "nunique"),
    has_WES=("WHOLE_EXOME_SCREEN", lambda x: x.eq("y").any()),
    has_WGS=("WHOLE_GENOME_SCREEN", lambda x: x.eq("y").any()),
)
patients["has_included_mutation"] = patients.patient_id.isin(records.patient_id)
patients["n_included_genes"] = (
    patients.patient_id.map(records.groupby("patient_id").gene_symbol.nunique())
    .fillna(0)
    .astype(int)
)
patients.to_csv(OUTPUT / "10_patient_denominator_audit.tsv.gz", sep="\t", index=False)
cohort_counts = (
    patients.groupby("cohort")
    .agg(
        n_evaluable=("patient_id", "nunique"),
        n_with_included_mutation=("has_included_mutation", "sum"),
    )
    .reset_index()
)
cohort_counts.to_csv(OUTPUT / "11_cohort_denominators.tsv", sep="\t", index=False)
assert genes.n_positive.le(denominator).all() and events.n_positive.le(denominator).all()
assert not union.event_id.duplicated().any() and not union.stop_gain.any()
assert set(existing_cbio.event_id).issubset(set(union.event_id))
assert all(
    abs(
        union.frequency_discovery_cosmic
        - union.n_positive_discovery_cosmic / union.n_evaluable_discovery_cosmic
    )
    < 1e-12
)
summary = {
    "status": "complete",
    "checked_at_utc": datetime.now(timezone.utc).isoformat(),
    "n_evaluable_patients": denominator,
    "n_evaluable_samples": len(samples),
    "n_confirmed_TCGA_patients": tcga.patient_id.nunique(),
    "n_patients_without_included_mutation": int((patients.n_included_genes == 0).sum()),
    "n_included_records": len(records),
    "n_observed_genes": len(genes),
    "n_exact_protein_events": len(events),
    "n_cosmic_hotspots": len(cosmic_hotspots),
    "n_cbio_hotspots": len(existing_cbio),
    "n_union_hotspots": len(union),
    "union_support": union.discovery_support.value_counts().to_dict(),
    "union_mutation_types": union.mutation_type.value_counts().to_dict(),
    "hotspot_change": comparison.change.value_counts().to_dict(),
    "n_protein_annotation_disagreements": int(records.protein_annotation_disagreement.sum()),
    "n_new_targets_requiring_sequence_reconstruction": int(
        (~union.event_id.isin(previous.event_id)).sum()
    ),
    "elapsed_seconds": round(time.monotonic() - started, 2),
    "memory_peak_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    "denominator_policy": "All registered clinical GC/GEJC WES/WGS individuals, including those without an eligible recorded mutation",
    "COSMIC_TCGA_policy": "Retained; only cBioPortal TCGA is excluded from discovery",
    "scope_change": "v102 CGC collection compared with v104 clinical GenomeScreens; release/product/denominator changes are jointly reported",
}
(ROOT / "00_qc/reassessment_qc.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2), flush=True)
