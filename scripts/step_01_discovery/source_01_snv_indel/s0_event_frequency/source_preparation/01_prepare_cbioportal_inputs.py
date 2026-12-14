# Biological logic | SNVs and indels | S0 Source preparation
# Link cBioPortal specimens to study-specific patients, disease eligibility and the
# sequencing assay.
# Preserve the original genomic, transcript and protein annotations through gene
# identity corrections.
# The sample universe must include eligible patients with no mutation in the gene under review.

"""Prepare twelve frozen cBioPortal studies for assay-aware mutation frequencies."""

from pathlib import Path
from datetime import datetime, timezone
import json
import os
import platform
import re
import resource
import time

import pandas as pd
import Bio
from Bio.Data.IUPACData import protein_letters_3to1

# =============================================================================
# Parameters
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[5]
BRANCH_ROOT = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL"
OUTPUT_DIR = BRANCH_ROOT / "01_input"
ASSAY_EVIDENCE = BRANCH_ROOT / "01_input/reference_data/study_assay_evidence.tsv"
ORIGIMED_PANEL = BRANCH_ROOT / "01_input/reference_data/reference/origimed_450_coding_genes.tsv"
GENE_IDENTITY_CORRECTIONS = (
    BRANCH_ROOT / "01_input/reference_data/reference/source_gene_identity_corrections.tsv"
)
CBIO_RAW = PROJECT_ROOT / "data/raw/02_cBioPortal"
ORIGIMED_RAW = PROJECT_ROOT / "data/raw/03_Chinese_cohort/01_data/pan_origimed_2020"
STUDY_SELECTION = CBIO_RAW / "01_input/reference_data/study_manifest.tsv"
HGNC_FILE = CBIO_RAW / "01_input/reference_data/hgnc_complete_set.txt"
PANEL_DIR = CBIO_RAW / "01_input/reference_data/gene_panels"
MEMORY_LIMIT_GIB = 12
N_THREADS = 1
GENOME_BUILD = "GRCh37"
STRICT_ONCOTREE = {"STAD", "DSTAD", "TSTAD", "PSTAD", "MSTAD", "SSRCC", "ISTAD", "GEJ"}
PROTEIN_CLASSES = {
    "Missense_Mutation",
    "Frame_Shift_Del",
    "Frame_Shift_Ins",
    "In_Frame_Del",
    "In_Frame_Ins",
    "Nonsense_Mutation",
    "Nonstop_Mutation",
    "Translation_Start_Site",
    "Splice_Site",
}
MISSING_VALUES = {"", "NA", "N/A", "None", "Not Available"}
SAMPLE_COLUMNS = [
    "study_id",
    "sample_id",
    "patient_id",
    "global_patient_id",
    "disease_group",
    "assay_class",
    "panel_id",
    "study_priority",
    "retained_primary",
]
MUTATION_COLUMNS = [
    "study_id",
    "sample_id",
    "global_patient_id",
    "disease_group",
    "assay_class",
    "panel_id",
    "retained_primary",
    "gene_symbol",
    "entrez_gene_id",
    "protein_change",
    "event_id",
    "genomic_event_id",
    "variant_classification",
    "source_file",
    "source_record_number",
    "protein_event_valid",
    "raw_gene_symbol",
    "raw_entrez_gene_id",
    "raw_transcript_id",
    "chromosome",
    "identity_action",
]
EXCLUSION_COLUMNS = [
    "study_id",
    "sample_id",
    "source_file",
    "source_record_number",
    "gene_symbol",
    "entrez_gene_id",
    "variant_classification",
    "protein_change_raw",
    "global_patient_id",
    "genomic_event_id",
    "raw_gene_symbol",
    "raw_entrez_gene_id",
    "raw_transcript_id",
    "chromosome",
    "identity_action",
    "reason",
    "action",
]


def read_table(path):
    """Read cBioPortal TSVs with comment metadata and occasional blank first lines."""
    with path.open(encoding="utf-8") as handle:
        header_row = next(
            i for i, line in enumerate(handle) if line.strip() and not line.startswith("#")
        )
    table = pd.read_csv(path, sep="\t", skiprows=header_row, dtype=str, keep_default_na=False)
    table = table.apply(lambda column: column.str.strip())
    return table.replace({value: "" for value in MISSING_VALUES if value})


def read_key_values(path):
    return {
        key.strip(): value.strip()
        for line in path.read_text(encoding="utf-8").splitlines()
        if ":" in line
        for key, value in [line.split(":", 1)]
    }


def canonical_protein_change(value):
    """Normalize explicit protein HGVS; uncertain/partial annotations remain invalid."""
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
    valid = value.startswith("p.") and any(re.fullmatch(p, value[2:]) for p in patterns)
    return value, bool(valid)


started = time.monotonic()
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT_GIB * 1024**3,) * 2)
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = str(N_THREADS)

# =============================================================================
# Frozen study selection, assay evidence, and gene nomenclature
# =============================================================================
selection = read_table(STUDY_SELECTION)
selection = selection[selection["include_primary"].str.upper().eq("TRUE")].copy()
origimed_selection = pd.DataFrame(
    [
        {
            "study_id": "pan_origimed_2020",
            "include_primary": "TRUE",
            "priority": "10",
            "assay_type": "TARGETED_PANEL",
            "filter_mode": "origimed_strict_gc",
            "cohort_assignment": "GC",
            "overlap_group": "ORIGIMED",
            "exclusion_reason": "",
        }
    ]
)
selection = pd.concat([selection, origimed_selection], ignore_index=True)
evidence = read_table(ASSAY_EVIDENCE)
assert selection["study_id"].is_unique and evidence["study_id"].is_unique
assert set(selection["study_id"]) == set(evidence["study_id"])
studies = selection.merge(evidence, on="study_id", how="left", validate="one_to_one")
assert set(studies["assay_class"]) <= {"WES", "WGS", "TARGETED_HYBRID_CAPTURE"}

hgnc = read_table(HGNC_FILE)
approved = hgnc[
    hgnc["status"].eq("Approved") & hgnc["entrez_id"].str.fullmatch(r"[1-9][0-9]*")
].copy()
unique_entrez = approved[~approved["entrez_id"].duplicated(keep=False)]
symbol_by_entrez = unique_entrez.set_index("entrez_id")["symbol"]
entrez_by_symbol = unique_entrez.set_index("symbol")["entrez_id"]
assert entrez_by_symbol.index.is_unique
location_chromosomes = unique_entrez[["symbol", "location"]].copy()
location_chromosomes["chromosomes"] = (
    location_chromosomes["location"].str.findall(r"(?<![A-Za-z0-9])([0-9]+|X|Y)(?=[pq])").map(set)
)
location_chromosomes.loc[
    location_chromosomes["location"].str.lower().eq("mitochondria"), "chromosomes"
] = pd.Series(
    [
        {"MT"}
        for _ in range(int(location_chromosomes["location"].str.lower().eq("mitochondria").sum()))
    ],
    index=location_chromosomes.index[
        location_chromosomes["location"].str.lower().eq("mitochondria")
    ],
)
single_chromosome = location_chromosomes[location_chromosomes["chromosomes"].map(len).eq(1)]
chromosome_by_symbol = single_chromosome.set_index("symbol")["chromosomes"].map(
    lambda values: next(iter(values))
)
corrections = read_table(GENE_IDENTITY_CORRECTIONS)
assert not corrections.duplicated(["source_file", "source_record_number"]).any()
assert corrections["decision"].eq("correct").all()
assert corrections["reference_genome"].eq(GENOME_BUILD).all()
assert corrections["locus_feature"].isin(["CDS", "exon"]).all()
correction_keys_applied = set()
symbol_aliases = {}
for column in ("prev_symbol", "alias_symbol"):
    expanded = (
        unique_entrez[["symbol", column]]
        .assign(alias=unique_entrez[column].str.split("|"))
        .explode("alias")
    )
    expanded = expanded[expanded["alias"].ne("")].drop_duplicates(["alias", "symbol"])
    unambiguous = expanded[~expanded["alias"].duplicated(keep=False)]
    for row in unambiguous.itertuples(index=False):
        symbol_aliases.setdefault(row.alias, row.symbol)

panel_records = []
panel_symbol_mapping = []
for panel_file in sorted(PANEL_DIR.glob("data_gene_panel_*.txt")):
    definition = read_key_values(panel_file)
    for symbol in definition["gene_list"].split():
        raw_symbol = symbol
        if symbol not in entrez_by_symbol.index:
            assert symbol in symbol_aliases, (panel_file.name, symbol)
            symbol = symbol_aliases[symbol]
            panel_symbol_mapping.append(
                {
                    "panel_id": definition["stable_id"].upper(),
                    "raw_symbol": raw_symbol,
                    "canonical_symbol": symbol,
                    "rule": "unique_approved_hgnc_previous_or_alias_symbol",
                }
            )
        panel_records.append(
            {
                "panel_id": definition["stable_id"].upper(),
                "gene_symbol": symbol,
                "entrez_gene_id": entrez_by_symbol[symbol],
                "coverage_scope": "full_coding_genes",
            }
        )
origimed_panel = read_table(ORIGIMED_PANEL)
for row in origimed_panel.itertuples(index=False):
    assert row.Entrez_Gene_Id in symbol_by_entrez.index, row.Entrez_Gene_Id
    panel_records.append(
        {
            "panel_id": "CSYS450",
            "gene_symbol": symbol_by_entrez[row.Entrez_Gene_Id],
            "entrez_gene_id": row.Entrez_Gene_Id,
            "coverage_scope": "full_coding_genes",
        }
    )
panels = pd.DataFrame(panel_records).drop_duplicates()
assert not panels.duplicated(["panel_id", "gene_symbol"]).any()
panel_keys = pd.Index(panels["panel_id"] + "|" + panels["gene_symbol"])

# =============================================================================
# Sample eligibility is established before reading mutation presence
# =============================================================================
sample_parts = []
clinical_all = {}
raw_directories = {}
source_inventory = []
study_qc = []
for study in studies.itertuples(index=False):
    directory = (
        ORIGIMED_RAW
        if study.study_id == "pan_origimed_2020"
        else CBIO_RAW / "01_dataset" / (study.study_id + ".tar") / study.study_id
    )
    raw_directories[study.study_id] = directory
    metadata = read_key_values(directory / "meta_study.txt")
    assert metadata["cancer_study_identifier"] == study.study_id
    clinical = read_table(directory / "data_clinical_sample.txt")
    if study.study_id == "pan_origimed_2020":
        clinical = clinical.rename(columns={"Tumor_Sample_Barcode": "SAMPLE_ID"})
    assert clinical["SAMPLE_ID"].is_unique
    cases = set(
        read_key_values(directory / "case_lists/cases_sequenced.txt")["case_list_ids"].split()
    )
    if study.filter_mode == "strict_oncotree":
        phenotype = clinical["ONCOTREE_CODE"].isin(STRICT_ONCOTREE)
        disease = clinical["ONCOTREE_CODE"].map(lambda value: "GEJC" if value == "GEJ" else "GC")
    elif study.filter_mode == "primary_site_gc_gej":
        phenotype = clinical["PRIMARY_SITE"].isin(["Gastric", "GEJ", "GE Junction"])
        disease = clinical["PRIMARY_SITE"].map(lambda value: "GC" if value == "Gastric" else "GEJC")
    elif study.filter_mode == "origimed_strict_gc":
        phenotype = clinical["CANCER_TYPE"].eq("Gastric Cancer") & clinical[
            "CANCER_TYPE_DETAILED"
        ].eq("Gastric Adenocarcinoma")
        disease = pd.Series("GC", index=clinical.index)
    else:
        assert study.filter_mode == "study_all", study.filter_mode
        phenotype = pd.Series(True, index=clinical.index)
        disease = pd.Series(study.cohort_assignment, index=clinical.index)
    clinical["sample_exclusion_reason"] = ""
    clinical.loc[~clinical["SAMPLE_ID"].isin(cases), "sample_exclusion_reason"] = (
        "sample_not_in_sequenced_case_list"
    )
    clinical.loc[~phenotype, "sample_exclusion_reason"] = "phenotype_outside_gc_gejc"
    clinical_all[study.study_id] = clinical.set_index("SAMPLE_ID")["sample_exclusion_reason"]
    selected = clinical[clinical["sample_exclusion_reason"].eq("")].copy()
    selected["disease_group"] = disease.loc[selected.index]
    assert selected["PATIENT_ID"].str.len().gt(0).all()
    if study.assay_class == "TARGETED_HYBRID_CAPTURE":
        if study.study_id == "pan_origimed_2020":
            selected["panel_id"] = "CSYS450"
        else:
            matrix = read_table(directory / "data_gene_panel_matrix.txt")
            assert matrix["SAMPLE_ID"].is_unique
            selected["panel_id"] = (
                selected["SAMPLE_ID"].map(matrix.set_index("SAMPLE_ID")["mutations"]).str.upper()
            )
            assert selected["panel_id"].notna().all(), study.study_id
        assert selected["panel_id"].isin(panels["panel_id"]).all()
    else:
        selected["panel_id"] = ""
    selected["study_id"] = study.study_id
    selected["assay_class"] = study.assay_class
    selected["study_priority"] = int(study.priority)
    selected["sample_id"] = selected["SAMPLE_ID"]
    selected["patient_id"] = selected["PATIENT_ID"]
    selected["global_patient_id"] = study.study_id + ":" + selected["patient_id"]
    if study.overlap_group == "MSK_EGC":
        matching = selected["patient_id"].str.fullmatch(r"P-[0-9]+")
        selected.loc[matching, "global_patient_id"] = "MSK:" + selected.loc[matching, "patient_id"]
    elif study.overlap_group == "UHK_PFG":
        pfg = selected["patient_id"].str.lower().str.extract(r"(pfg[0-9]+)", expand=False)
        selected.loc[pfg.notna(), "global_patient_id"] = "UHK_PFG:" + pfg[pfg.notna()]
    sample_parts.append(selected[SAMPLE_COLUMNS[:-1]])
    for name in (
        "meta_study.txt",
        "meta_mutations.txt",
        "data_clinical_sample.txt",
        "case_lists/cases_sequenced.txt",
        "data_mutations.txt",
    ):
        source = directory / name
        source_inventory.append(
            {"path": str(source.relative_to(PROJECT_ROOT)), "size_bytes": source.stat().st_size}
        )
    panel_matrix = directory / "data_gene_panel_matrix.txt"
    if study.assay_class == "TARGETED_HYBRID_CAPTURE" and panel_matrix.exists():
        source_inventory.append(
            {
                "path": str(panel_matrix.relative_to(PROJECT_ROOT)),
                "size_bytes": panel_matrix.stat().st_size,
            }
        )
samples = pd.concat(sample_parts, ignore_index=True)
assert not samples.duplicated(["study_id", "sample_id"]).any()
patient_study = (
    samples[["global_patient_id", "study_id", "study_priority"]]
    .drop_duplicates()
    .sort_values(["global_patient_id", "study_priority", "study_id"])
)
chosen_study = patient_study.drop_duplicates("global_patient_id").set_index("global_patient_id")[
    "study_id"
]
samples["retained_primary"] = (
    samples["study_id"]
    .eq(samples["global_patient_id"].map(chosen_study))
    .map({True: "true", False: "false"})
)

# =============================================================================
# Mutation cleaning retains gene-level rows with uncertain protein annotations
# =============================================================================
mutation_parts = []
exclusion_parts = []
for study in studies.itertuples(index=False):
    source = raw_directories[study.study_id] / "data_mutations.txt"
    mutation = read_table(source)
    mutation["source_record_number"] = mutation.index + 1
    mutation["source_file"] = str(source.relative_to(PROJECT_ROOT))
    mutation["study_id"] = study.study_id
    mutation["sample_id"] = mutation["Tumor_Sample_Barcode"]
    mutation["raw_gene_symbol"] = mutation["Hugo_Symbol"]
    mutation["raw_entrez_gene_id"] = mutation["Entrez_Gene_Id"]
    mutation["raw_transcript_id"] = mutation["Transcript_ID"]
    mutation["chromosome"] = mutation["Chromosome"]
    mutation["entrez_gene_id"] = mutation["Entrez_Gene_Id"].str.strip()
    mapped_symbol = mutation["entrez_gene_id"].map(symbol_by_entrez)
    symbol_from_name = mutation["Hugo_Symbol"].where(
        mutation["Hugo_Symbol"].isin(entrez_by_symbol.index),
        mutation["Hugo_Symbol"].map(symbol_aliases),
    )
    mutation["gene_symbol"] = mapped_symbol.fillna(symbol_from_name).fillna(mutation["Hugo_Symbol"])
    mutation["identity_action"] = (
        mutation["gene_symbol"]
        .eq(mutation["raw_gene_symbol"])
        .map({True: "source_gene_identity_retained", False: "hgnc_name_normalized"})
    )
    missing_entrez = ~mutation["entrez_gene_id"].isin(symbol_by_entrez.index)
    known_symbol = mutation["gene_symbol"].isin(entrez_by_symbol.index)
    mutation.loc[missing_entrez & known_symbol, "entrez_gene_id"] = mutation.loc[
        missing_entrez & known_symbol, "gene_symbol"
    ].map(entrez_by_symbol)
    mutation["variant_classification"] = mutation["Variant_Classification"]
    for optional in ("HGVSp_Short", "HGVSp", "Mutation_Status", "NCBI_Build"):
        if optional not in mutation:
            mutation[optional] = ""
    mutation["protein_change_raw"] = mutation["HGVSp_Short"].where(
        ~mutation["HGVSp_Short"].isin(MISSING_VALUES), mutation["HGVSp"]
    )
    # Apply only reviewed, source-record-specific GRCh37 transcript/locus corrections.
    source_corrections = corrections[
        corrections["source_file"].eq(str(source.relative_to(PROJECT_ROOT)))
    ]
    for correction in source_corrections.itertuples(index=False):
        index = int(correction.source_record_number) - 1
        assert index in mutation.index
        original = mutation.loc[index]
        assert original["sample_id"] == correction.sample_id
        assert original["gene_symbol"] == correction.gene_symbol
        assert original["entrez_gene_id"] == correction.entrez_gene_id
        for field in (
            "Hugo_Symbol",
            "Entrez_Gene_Id",
            "NCBI_Build",
            "Chromosome",
            "Start_Position",
            "End_Position",
            "Reference_Allele",
            "Tumor_Seq_Allele2",
            "Transcript_ID",
            "HGVSc",
            "HGVSp_Short",
            "HGVSp",
        ):
            assert original[field] == getattr(correction, "raw_" + field), (
                study.study_id,
                correction.source_record_number,
                field,
            )
        assert (
            symbol_by_entrez[correction.corrected_entrez_gene_id]
            == correction.corrected_gene_symbol
        )
        reference_chromosome = correction.reference_chromosome.removeprefix("chr")
        assert original["Chromosome"].removeprefix("chr") == reference_chromosome
        assert chromosome_by_symbol[correction.corrected_gene_symbol] == reference_chromosome
        source_transcript = original["Transcript_ID"].split(".", 1)[0]
        assert source_transcript == correction.reference_transcript_id.split(".", 1)[0]
        start, end = int(original["Start_Position"]), int(original["End_Position"])
        assert (
            int(correction.reference_transcript_start_1based)
            <= min(start, end)
            <= max(start, end)
            <= int(correction.reference_transcript_end_1based)
        )
        assert (
            int(correction.locus_feature_start_1based)
            <= min(start, end)
            <= max(start, end)
            <= int(correction.locus_feature_end_1based)
        )
        mutation.loc[index, "gene_symbol"] = correction.corrected_gene_symbol
        mutation.loc[index, "entrez_gene_id"] = correction.corrected_entrez_gene_id
        mutation.loc[index, "identity_action"] = "corrected_gene_from_grch37_transcript"
        correction_keys_applied.add((correction.source_file, correction.source_record_number))
    statuses = mutation["Mutation_Status"].str.upper()
    allowed_statuses = {"SOMATIC", "SOMATIC_VS_POOL"}
    if study.assay_class in {"WES", "WGS"} or study.study_id == "pan_origimed_2020":
        allowed_statuses |= {"", "NA"}
    mutation = mutation.merge(
        samples[samples["study_id"].eq(study.study_id)].drop(
            columns=["study_id", "patient_id", "study_priority"]
        ),
        on="sample_id",
        how="left",
        validate="many_to_one",
        sort=False,
    )
    reasons = (
        mutation["sample_id"]
        .map(clinical_all[study.study_id])
        .fillna("sample_missing_from_clinical")
    )
    reasons = reasons.where(~reasons.eq(""), "")
    reasons = reasons.mask(
        reasons.eq("") & ~mutation["variant_classification"].isin(PROTEIN_CLASSES),
        "consequence_outside_protein_altering_classes",
    )
    reasons = reasons.mask(
        reasons.eq("") & ~statuses.isin(allowed_statuses), "mutation_status_not_eligible"
    )
    identity = (
        mutation["Chromosome"].ne("")
        & mutation["Start_Position"].str.fullmatch(r"[1-9][0-9]*")
        & mutation["End_Position"].str.fullmatch(r"[1-9][0-9]*")
        & ~(
            mutation["Reference_Allele"].isin(["", "-"])
            & mutation["Tumor_Seq_Allele2"].isin(["", "-"])
        )
    )
    reasons = reasons.mask(reasons.eq("") & ~identity, "invalid_genomic_event_identity")
    reasons = reasons.mask(
        reasons.eq("") & ~mutation["gene_symbol"].isin(entrez_by_symbol.index),
        "gene_not_resolved_to_approved_hgnc",
    )
    expected_chromosome = mutation["gene_symbol"].map(chromosome_by_symbol)
    observed_chromosome = mutation["chromosome"].str.removeprefix("chr").replace({"M": "MT"})
    standard_chromosomes = {str(value) for value in range(1, 23)} | {"X", "Y", "MT"}
    chromosome_conflict = (
        expected_chromosome.isin(standard_chromosomes)
        & observed_chromosome.isin(standard_chromosomes)
        & expected_chromosome.ne(observed_chromosome)
    )
    unresolved_conflict = reasons.eq("") & chromosome_conflict
    mutation.loc[unresolved_conflict, "identity_action"] = "excluded_gene_identity_conflict"
    reasons = reasons.mask(unresolved_conflict, "excluded_gene_identity_conflict")
    covered = (mutation["panel_id"].fillna("") + "|" + mutation["gene_symbol"]).isin(panel_keys)
    reasons = reasons.mask(
        reasons.eq("") & mutation["assay_class"].eq("TARGETED_HYBRID_CAPTURE") & ~covered,
        "gene_outside_sample_coding_panel",
    )
    build = mutation["NCBI_Build"].replace(
        {"": GENOME_BUILD, "37": GENOME_BUILD, "hg19": GENOME_BUILD, "b37": GENOME_BUILD}
    )
    mutation["genomic_event_id"] = (
        build
        + ":"
        + mutation["Chromosome"]
        + ":"
        + mutation["Start_Position"]
        + ":"
        + mutation["End_Position"]
        + ":"
        + mutation["Reference_Allele"]
        + ":"
        + mutation["Tumor_Seq_Allele2"]
    ).where(identity, "")
    excluded = mutation.loc[reasons.ne(""), EXCLUSION_COLUMNS[:-2]].copy()
    excluded["reason"] = reasons[reasons.ne("")]
    excluded["action"] = "excluded_mutation_record"
    exclusion_parts.append(excluded)
    retained = mutation[reasons.eq("")].copy()
    assert not chromosome_conflict[reasons.eq("")].any()
    build = retained["NCBI_Build"].replace(
        {"": GENOME_BUILD, "37": GENOME_BUILD, "hg19": GENOME_BUILD, "b37": GENOME_BUILD}
    )
    assert build.eq(GENOME_BUILD).all(), (study.study_id, build.unique())
    normalized = {
        value: canonical_protein_change(value) for value in retained["protein_change_raw"].unique()
    }
    retained["protein_change"] = retained["protein_change_raw"].map(
        lambda value: normalized[value][0]
    )
    protein_valid = retained["protein_change_raw"].map(
        lambda value: normalized[value][1]
    ) & retained["variant_classification"].ne("Splice_Site")
    retained["protein_event_valid"] = protein_valid.map({True: "true", False: "false"})
    retained["event_id"] = (retained["gene_symbol"] + " " + retained["protein_change"]).where(
        protein_valid, ""
    )
    retained["genomic_event_id"] = (
        build
        + ":"
        + retained["Chromosome"]
        + ":"
        + retained["Start_Position"]
        + ":"
        + retained["End_Position"]
        + ":"
        + retained["Reference_Allele"]
        + ":"
        + retained["Tumor_Seq_Allele2"]
    )
    uncertain = retained.loc[~protein_valid, EXCLUSION_COLUMNS[:-2]].copy()
    uncertain["reason"] = "protein_annotation_not_exact_or_splice_site"
    uncertain["action"] = "retained_gene_only"
    exclusion_parts.append(uncertain)
    mutation_parts.append(retained[MUTATION_COLUMNS])
    study_samples = samples[samples["study_id"].eq(study.study_id)]
    primary = study_samples[study_samples["retained_primary"].eq("true")]
    study_qc.append(
        {
            "study_id": study.study_id,
            "raw_mutation_rows": len(mutation),
            "selected_samples": len(study_samples),
            "selected_patients": study_samples["global_patient_id"].nunique(),
            "primary_samples": len(primary),
            "primary_patients": primary["global_patient_id"].nunique(),
            "retained_mutation_records": len(retained),
            "excluded_mutation_records": len(excluded),
            "protein_valid_records": int(protein_valid.sum()),
            "gene_only_records": int((~protein_valid).sum()),
            "gene_identity_corrections_applied": len(source_corrections),
            "retained_gene_identity_corrections": int(
                retained["identity_action"].eq("corrected_gene_from_grch37_transcript").sum()
            ),
            "excluded_gene_identity_conflicts": int(unresolved_conflict.sum()),
        }
    )

# =============================================================================
# Scientific QC and isolated export
# =============================================================================
mutations = pd.concat(mutation_parts, ignore_index=True)
exclusions = pd.concat(exclusion_parts, ignore_index=True)
assert not mutations.duplicated(["source_file", "source_record_number"]).any()
assert mutations["global_patient_id"].notna().all()
assert set(zip(mutations["study_id"], mutations["sample_id"])) <= set(
    zip(samples["study_id"], samples["sample_id"])
)
assert (
    samples.groupby("global_patient_id")["retained_primary"]
    .apply(lambda values: values.eq("true").any())
    .all()
)
assert (
    samples[samples["retained_primary"].eq("true")]
    .groupby("global_patient_id")["study_id"]
    .nunique()
    .eq(1)
    .all()
)
assert all(
    row["raw_mutation_rows"] == row["retained_mutation_records"] + row["excluded_mutation_records"]
    for row in study_qc
)
assert correction_keys_applied == set(
    zip(corrections["source_file"], corrections["source_record_number"])
)
qc = pd.DataFrame(study_qc)
qc["status"] = "pass"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
samples[SAMPLE_COLUMNS].to_csv(OUTPUT_DIR / "01_sample_manifest.tsv", sep="\t", index=False)
mutations[MUTATION_COLUMNS].to_csv(OUTPUT_DIR / "02_mutation_records.tsv", sep="\t", index=False)
panels.to_csv(OUTPUT_DIR / "03_panel_genes.tsv", sep="\t", index=False)
exclusions[EXCLUSION_COLUMNS].to_csv(OUTPUT_DIR / "04_input_exclusions.tsv", sep="\t", index=False)
studies.to_csv(OUTPUT_DIR / "05_study_manifest.tsv", sep="\t", index=False)
qc.to_csv(OUTPUT_DIR / "qc.tsv", sep="\t", index=False)
metadata = {
    "completed_at_utc": datetime.now(timezone.utc).isoformat(),
    "status": "complete",
    "genome_build": GENOME_BUILD,
    "n_threads": N_THREADS,
    "memory_limit_gib": MEMORY_LIMIT_GIB,
    "software_versions": {
        "python": platform.python_version(),
        "pandas": pd.__version__,
        "biopython": Bio.__version__,
    },
    "elapsed_seconds": time.monotonic() - started,
    "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    "study_count": len(studies),
    "selected_samples": len(samples),
    "primary_samples": int(samples["retained_primary"].eq("true").sum()),
    "unique_primary_patients": samples.loc[
        samples["retained_primary"].eq("true"), "global_patient_id"
    ].nunique(),
    "mutation_records": len(mutations),
    "protein_valid_records": int(mutations["protein_event_valid"].eq("true").sum()),
    "excluded_mutation_records": int(exclusions["action"].eq("excluded_mutation_record").sum()),
    "gene_only_mutation_records": int(exclusions["action"].eq("retained_gene_only").sum()),
    "patient_deduplication": "lowest priority then study_id; keep all selected samples in the chosen study",
    "study_frequency_scope": "all selected samples including retained_primary=false",
    "source_record_number_definition": "1-based data record after MAF header, excluding comment and blank lines",
    "denominator_basis": "sequenced clinical samples and assay/panel membership, independent of mutation presence",
    "protein_annotation_rule": "HGVS one-letter canonical explicit substitution/stop/frameshift/indel; uncertain protein annotations and splice sites retained for gene analysis only",
    "panel_symbol_mapping": panel_symbol_mapping,
    "gene_identity_corrections_applied": len(correction_keys_applied),
    "retained_identity_action_counts": mutations["identity_action"].value_counts().to_dict(),
    "excluded_gene_identity_conflicts": int(
        exclusions["reason"].eq("excluded_gene_identity_conflict").sum()
    ),
    "gene_identity_policy": "Apply reviewed source_file plus data-record-number corrections only after raw-field, exact ENST and GRCh37 exonic locus assertions; exclude remaining explicit chromosome conflicts before panel coverage.",
    "reference_files": [
        str(path.relative_to(PROJECT_ROOT))
        for path in (
            STUDY_SELECTION,
            ASSAY_EVIDENCE,
            HGNC_FILE,
            ORIGIMED_PANEL,
            GENE_IDENTITY_CORRECTIONS,
        )
    ],
    "impact_panel_definition_files": [
        str(path.relative_to(PROJECT_ROOT))
        for path in sorted(PANEL_DIR.glob("data_gene_panel_*.txt"))
    ],
    "source_inventory": source_inventory,
}
(OUTPUT_DIR / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
print(qc.to_string(index=False))
print(
    json.dumps(
        {key: value for key, value in metadata.items() if key != "source_inventory"}, indent=2
    )
)
