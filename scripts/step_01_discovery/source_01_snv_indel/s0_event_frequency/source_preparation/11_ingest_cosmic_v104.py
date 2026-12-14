# Biological logic | SNVs and indels | S0 Source preparation
# Select clinical GC/GEJC specimens from COSMIC v104 genome or exome screens.
# Exclude model systems and join somatic records to eligible specimens.
# Preserve the specimen-to-patient relationship so repeated specimens do not inflate
# downstream recurrence.

"""Verify COSMIC v104 archives and select GC/GEJC clinical WES/WGS observations."""

from pathlib import Path
from datetime import datetime, timezone
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import gzip
import hashlib
import json
import resource
import tarfile
import time
import pandas as pd

# =============================================================================
# Parameters
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[5]
RAW_ROOT = PROJECT_ROOT / "data/raw/01_COSMIC/v104"
OUTPUT_ROOT = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL/05_cosmic_v104"
OFFICIAL_FILE = OUTPUT_ROOT / "00_qc/official_v104_files.json"
CHUNK_ROWS = 150000
MEMORY_LIMIT_GIB = 12
MODEL_SAMPLE_TYPES = {"cell-line", "organoid culture", "xenograft"}
SAMPLE_COLUMNS = [
    "COSMIC_SAMPLE_ID",
    "SAMPLE_NAME",
    "COSMIC_PHENOTYPE_ID",
    "TUMOUR_ID",
    "SAMPLE_TYPE",
    "INDIVIDUAL_ID",
    "WHOLE_GENOME_SCREEN",
    "WHOLE_EXOME_SCREEN",
    "TARGETED_SCREEN",
    "RNASEQ_SCREEN",
    "TUMOUR_SOURCE",
    "NORMAL_TISSUE_TESTED",
]

os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT_GIB * 1024**3,) * 2)
started = time.monotonic()
for name in ["00_qc", "01_input", "02_output"]:
    (OUTPUT_ROOT / name).mkdir(parents=True, exist_ok=True)
official = json.loads(OFFICIAL_FILE.read_text())
archive_qc = []
for spec in official["files"]:
    path = RAW_ROOT / spec["filename"]
    expected = {h["algorithm"]: h["hash"] for h in spec["checksums"]}
    digest = hashlib.sha256()
    read_bytes = 0
    with path.open("rb") as handle:
        while block := handle.read(8 * 1024**2):
            digest.update(block)
            read_bytes += len(block)
    assert digest.hexdigest() == expected["sha256"], f"Transfer checksum mismatch: {path.name}"
    with tarfile.open(path, "r:") as archive:
        members = archive.getmembers()
        assert len(members) == 2 and all(m.isfile() for m in members)
        assert all(Path(m.name).name == m.name for m in members)
        for member in members:
            if member.name.startswith("README"):
                (OUTPUT_ROOT / "00_qc" / member.name).write_bytes(
                    archive.extractfile(member).read()
                )
    archive_qc.append(
        {
            "filename": path.name,
            "bytes": read_bytes,
            "sha256": digest.hexdigest(),
            "official_match": True,
        }
    )
    print(f"Archive verified: {path.name}", flush=True)
(OUTPUT_ROOT / "00_qc/remote_archive_checksums.json").write_text(
    json.dumps(archive_qc, indent=2) + "\n"
)

# Retain the established site/histology definition, using the current release.
with tarfile.open(RAW_ROOT / "Cosmic_Classification_Tsv_v104_GRCh38.tar", "r:") as archive:
    member = next(m for m in archive.getmembers() if m.name.endswith(".tsv.gz"))
    with gzip.GzipFile(fileobj=archive.extractfile(member)) as handle:
        classification = pd.read_csv(handle, sep="\t", dtype=str, keep_default_na=False)
assert classification.COSMIC_PHENOTYPE_ID.is_unique
stomach = classification.PRIMARY_SITE.eq("stomach") & classification.PRIMARY_HISTOLOGY.eq(
    "carcinoma"
)
site = classification.SITE_SUBTYPE_1.isin(["NS", "gastroesophageal_junction"])
adeno = classification.HISTOLOGY_SUBTYPE_1.str.contains("adenocarcinoma", regex=False)
excluded_histology = classification.HISTOLOGY_SUBTYPE_1.str.contains("small_cell|adenosquamous")
classification["included"] = stomach & site & adeno & ~excluded_histology
classification["cohort"] = ""
classification.loc[classification.included & classification.SITE_SUBTYPE_1.eq("NS"), "cohort"] = (
    "GC"
)
classification.loc[
    classification.included & classification.SITE_SUBTYPE_1.eq("gastroesophageal_junction"),
    "cohort",
] = "GEJC"
classification.loc[stomach].to_csv(
    OUTPUT_ROOT / "01_input/01_phenotype_audit.tsv", sep="\t", index=False
)
phenotypes = classification.loc[classification.included].copy()
phenotype_ids = set(phenotypes.COSMIC_PHENOTYPE_ID)

sample_parts = []
total_sample_rows = 0
with tarfile.open(RAW_ROOT / "Cosmic_Sample_Tsv_v104_GRCh38.tar", "r:") as archive:
    member = next(m for m in archive.getmembers() if m.name.endswith(".tsv.gz"))
    with gzip.GzipFile(fileobj=archive.extractfile(member)) as handle:
        for part in pd.read_csv(
            handle,
            sep="\t",
            dtype=str,
            keep_default_na=False,
            usecols=SAMPLE_COLUMNS,
            chunksize=CHUNK_ROWS,
        ):
            total_sample_rows += len(part)
            sample_parts.append(part.loc[part.COSMIC_PHENOTYPE_ID.isin(phenotype_ids)].copy())
samples = pd.concat(sample_parts, ignore_index=True).merge(
    phenotypes[["COSMIC_PHENOTYPE_ID", "cohort"]], on="COSMIC_PHENOTYPE_ID", validate="many_to_one"
)
assert samples.COSMIC_SAMPLE_ID.is_unique
samples["DNA_WES_WGS"] = samples.WHOLE_GENOME_SCREEN.eq("y") | samples.WHOLE_EXOME_SCREEN.eq("y")
samples["derived_model"] = samples.SAMPLE_TYPE.isin(MODEL_SAMPLE_TYPES)
samples["included"] = samples.DNA_WES_WGS & ~samples.derived_model
samples["exclusion_reason"] = ""
samples.loc[~samples.DNA_WES_WGS, "exclusion_reason"] = "no_DNA_WES_WGS_flag"
samples.loc[samples.DNA_WES_WGS & samples.derived_model, "exclusion_reason"] = (
    "derived_model_not_clinical_patient_specimen"
)
samples["assay_class"] = "not_eligible"
samples.loc[
    samples.WHOLE_GENOME_SCREEN.eq("y") & ~samples.WHOLE_EXOME_SCREEN.eq("y"), "assay_class"
] = "WGS"
samples.loc[
    ~samples.WHOLE_GENOME_SCREEN.eq("y") & samples.WHOLE_EXOME_SCREEN.eq("y"), "assay_class"
] = "WES"
samples.loc[
    samples.WHOLE_GENOME_SCREEN.eq("y") & samples.WHOLE_EXOME_SCREEN.eq("y"), "assay_class"
] = "WES_and_WGS"
eligible = samples.loc[samples.included].copy()
assert eligible.INDIVIDUAL_ID.ne("").all()
assert not eligible.SAMPLE_TYPE.str.contains("culture|cell.line|xenograft", case=False).any()
eligible["patient_id"] = "COSMIC:" + eligible.INDIVIDUAL_ID
assert eligible.groupby("patient_id").cohort.nunique().max() == 1
samples.to_csv(OUTPUT_ROOT / "01_input/02_sample_admission.tsv.gz", sep="\t", index=False)
eligible.to_csv(OUTPUT_ROOT / "01_input/03_eligible_samples.tsv", sep="\t", index=False)
print(
    f"Sample registry: {len(eligible)} specimens / {eligible.patient_id.nunique()} patients; {len(phenotypes)} phenotypes",
    flush=True,
)

# Parse the complete gzip stream: this also verifies its final CRC and length.
# Save all selected-phenotype observations, including model/exclusion records,
# so cohort and consequence policies can be reviewed without rescanning pan-cancer.
selected_sample_ids = set(samples.COSMIC_SAMPLE_ID)
eligible_sample_ids = set(eligible.COSMIC_SAMPLE_ID)
all_rows = kept_rows = eligible_rows = 0
genes = set()
status_counts = {}
last_update = time.monotonic()
output_path = OUTPUT_ROOT / "01_input/04_gc_gejc_genome_screen_records.tsv.gz"
with (
    tarfile.open(RAW_ROOT / "Cosmic_GenomeScreensMutant_Tsv_v104_GRCh38.tar", "r:") as archive,
    gzip.open(output_path, "wt", encoding="utf-8", newline="") as output,
):
    member = next(m for m in archive.getmembers() if m.name.endswith(".tsv.gz"))
    with gzip.GzipFile(fileobj=archive.extractfile(member)) as handle:
        for part in pd.read_csv(
            handle, sep="\t", dtype=str, keep_default_na=False, chunksize=CHUNK_ROWS
        ):
            assert len(part.columns) == 26
            part["source_record_number"] = part.index + 1
            all_rows += len(part)
            selected = part.loc[
                part.COSMIC_SAMPLE_ID.isin(selected_sample_ids)
                | part.COSMIC_PHENOTYPE_ID.isin(phenotype_ids)
            ]
            if len(selected):
                selected.to_csv(output, sep="\t", index=False, header=kept_rows == 0)
                kept_rows += len(selected)
                selected_eligible = selected.loc[
                    selected.COSMIC_SAMPLE_ID.isin(eligible_sample_ids)
                ]
                eligible_rows += len(selected_eligible)
                genes.update(selected_eligible.GENE_SYMBOL)
                for (
                    status,
                    count,
                ) in selected_eligible.MUTATION_SOMATIC_STATUS.value_counts().items():
                    status_counts[status] = status_counts.get(status, 0) + int(count)
            if time.monotonic() - last_update >= 25:
                print(
                    f"Parsed {all_rows:,} pan-cancer rows; retained {kept_rows:,} GC/GEJC rows",
                    flush=True,
                )
                last_update = time.monotonic()

metadata = {
    "status": "complete",
    "checked_at_utc": datetime.now(timezone.utc).isoformat(),
    "release": "v104",
    "genome_build": "GRCh38",
    "annotation": "COSMIC supplied transcript and HGVS",
    "official_archive_checksums_pass": True,
    "gzip_integrity_all_three_products": "pass",
    "total_classification_rows": len(classification),
    "n_selected_phenotypes": len(phenotypes),
    "total_sample_registry_rows": total_sample_rows,
    "GC_GEJC_registry_samples": len(samples),
    "DNA_WES_WGS_registry_samples": int(samples.DNA_WES_WGS.sum()),
    "excluded_model_samples": int((samples.DNA_WES_WGS & samples.derived_model).sum()),
    "n_evaluable_samples": len(eligible),
    "n_evaluable_patients": eligible.patient_id.nunique(),
    "patient_deduplication": "COSMIC INDIVIDUAL_ID; union of eligible clinical samples",
    "n_genome_screen_pan_cancer_rows": all_rows,
    "n_selected_GC_GEJC_rows": kept_rows,
    "n_eligible_raw_rows": eligible_rows,
    "n_eligible_observed_genes": len(genes),
    "raw_somatic_status_counts": status_counts,
    "elapsed_seconds": round(time.monotonic() - started, 2),
    "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
}
(OUTPUT_ROOT / "00_qc/ingestion_qc.json").write_text(json.dumps(metadata, indent=2) + "\n")
print(json.dumps(metadata), flush=True)
