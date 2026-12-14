# Biological logic | SNVs and indels | S0 Source preparation
# Add eligible cBioPortal studies to the existing sample and assay tables.
# Resolve documented donor aliases across studies before counting patients.
# Keep source transcripts, HGVS values, panel membership and excluded clinical records available
# for the expanded frequency analysis.

"""Extend frozen inputs with four studies, preserving source HGVS and patient scope."""

from pathlib import Path
from datetime import datetime, timezone
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import json
import re
import resource
import pandas as pd
from Bio.Data.IUPACData import protein_letters_3to1

# =============================================================================
# Parameters
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[5]
BRANCH = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL"
BASELINE = BRANCH / "01_input"
AUDIT = BRANCH / "07_cbioportal_update_audit"
OUTPUT = BRANCH / "08_cbioportal_expansion/01_input"
RAW_ROOT = PROJECT_ROOT / "data/raw/02_cBioPortal/02_expansion_20260923"
HGNC = PROJECT_ROOT / "data/raw/02_cBioPortal/01_input/reference_data/hgnc_complete_set.txt"
STUDIES = {
    "msk_impact_50k_2026": ("TARGETED_HYBRID_CAPTURE", 5),
    "pancan_pcawg_2020": ("WGS", 20),
    "pog570_bcgsc_2020": ("WGS", 10),
    "metastatic_solid_tumors_mich_2017": ("WES", 10),
}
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
GENOME_BUILD = "GRCh37"
MEMORY_LIMIT_GIB = 12
CHUNK_ROWS = 100000


def read_table(path):
    with path.open() as handle:
        skip = next(i for i, line in enumerate(handle) if line.strip() and not line.startswith("#"))
    return (
        pd.read_csv(path, sep="\t", skiprows=skip, dtype=str, keep_default_na=False)
        .apply(lambda col: col.str.strip())
        .replace({x: "" for x in MISSING_VALUES if x})
    )


def key_values(path):
    return {
        key.strip(): value.strip()
        for line in path.read_text().splitlines()
        if ":" in line
        for key, value in [line.split(":", 1)]
    }


def canonical_protein_change(value):
    """Use the accepted explicit-HGVS grammar; never infer a new transcript."""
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


def main():
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT_GIB * 1024**3,) * 2)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    downloads = json.loads((RAW_ROOT / "download_manifest.json").read_text())
    assert {x["study_id"] for x in downloads} == set(STUDIES)
    assert all(x["status"] == "verified" for x in downloads)
    baseline_samples = read_table(BASELINE / "01_sample_manifest.tsv")
    baseline_mutations = read_table(BASELINE / "02_mutation_records.tsv")
    panels = read_table(BASELINE / "03_panel_genes.tsv")
    panel_keys = set(panels.panel_id + "|" + panels.gene_symbol)
    hgnc = read_table(HGNC)
    approved = hgnc[hgnc.status.eq("Approved") & hgnc.entrez_id.str.fullmatch(r"[1-9][0-9]*")]
    approved = approved[~approved.entrez_id.duplicated(keep=False)]
    symbol_by_entrez = approved.set_index("entrez_id").symbol
    entrez_by_symbol = approved.set_index("symbol").entrez_id
    aliases = {}
    for column in ["prev_symbol", "alias_symbol"]:
        expanded = (
            approved[["symbol", column]]
            .assign(alias=lambda d: d[column].str.split("|"))
            .explode("alias")
        )
        expanded = expanded[expanded.alias.ne("")].drop_duplicates(["alias", "symbol"])
        for row in expanded[~expanded.alias.duplicated(keep=False)].itertuples():
            aliases.setdefault(row.alias, row.symbol)
    locations = (
        approved.set_index("symbol")
        .location.str.findall(r"(?<![A-Za-z0-9])([0-9]+|X|Y)(?=[pq])")
        .map(set)
    )
    chromosome_by_symbol = locations[locations.map(len).eq(1)].map(lambda s: next(iter(s)))
    mitochondrial = approved.loc[approved.location.str.lower().eq("mitochondria"), "symbol"]
    chromosome_by_symbol = pd.concat([chromosome_by_symbol, pd.Series("MT", index=mitochondrial)])
    live_profiles = read_table(AUDIT / "priority_gc_gene_panel_data.tsv")
    pcawg_projects = read_table(AUDIT / "pcawg_gc_project_crosswalk.tsv")
    pcawg_aliases = read_table(
        OUTPUT.parent / "01_input/reference_data/pcawg_oncosg_official_patient_crosswalk.tsv"
    )
    pcawg_aliases = (
        pcawg_aliases[pcawg_aliases.overlap_existing_oncosg.eq("True")]
        .set_index("patientId")
        .global_patient_id
    )
    sample_parts = [baseline_samples.drop(columns="retained_primary")]
    mutation_parts = [baseline_mutations.drop(columns="retained_primary")]
    exclusions, clinical_audits, qc, provenance = [], [], [], []
    new_study_rows = []

    for study, (assay, priority) in STUDIES.items():
        directory = RAW_ROOT / study
        meta = key_values(directory / "meta_study.txt")
        mutation_meta = key_values(directory / "meta_mutations.txt")
        assert meta["cancer_study_identifier"] == study
        assert mutation_meta["datatype"] == "MAF"
        assert meta.get("reference_genome", "hg19") == "hg19"
        clinical = read_table(directory / "data_clinical_sample.txt")
        assert clinical.SAMPLE_ID.is_unique
        sequenced = set(
            key_values(directory / "case_lists/cases_sequenced.txt")["case_list_ids"].split()
        )
        phenotype = clinical.ONCOTREE_CODE.isin(STRICT_ONCOTREE)
        clinical["exclusion_reason"] = ""
        clinical.loc[~clinical.SAMPLE_ID.isin(sequenced), "exclusion_reason"] = (
            "not_mutation_profiled"
        )
        clinical.loc[~phenotype, "exclusion_reason"] = "outside_strict_gc_gejc_phenotype"
        if study == "pancan_pcawg_2020":
            assert clinical.PROJECT_CODE.notna().all()
            cross = pcawg_projects.set_index("sampleId").project_code
            gc = clinical[phenotype]
            assert gc.PROJECT_CODE.eq(gc.SAMPLE_ID.map(cross)).all()
            clinical.loc[phenotype & clinical.PROJECT_CODE.ne("GACA-CN"), "exclusion_reason"] = (
                "TCGA_STAD_US_excluded"
            )
        selected = clinical[clinical.exclusion_reason.eq("")].copy()
        live = live_profiles[
            live_profiles.study_id.eq(study) & live_profiles.profiled.str.lower().eq("true")
        ]
        if study == "pancan_pcawg_2020":
            live = live[
                live.sampleId.isin(
                    pcawg_projects.loc[pcawg_projects.project_code.eq("GACA-CN"), "sampleId"]
                )
            ]
        assert set(selected.SAMPLE_ID) == set(live.sampleId), study
        assert (
            selected.set_index("SAMPLE_ID")
            .PATIENT_ID.sort_index()
            .equals(live.set_index("sampleId").patientId.sort_index().rename("PATIENT_ID"))
        ), study
        selected["sample_id"] = selected.SAMPLE_ID
        selected["patient_id"] = selected.PATIENT_ID
        assert selected.patient_id.ne("").all()
        selected["disease_group"] = selected.ONCOTREE_CODE.map(
            lambda x: "GEJC" if x == "GEJ" else "GC"
        )
        selected["study_id"], selected["assay_class"], selected["study_priority"] = (
            study,
            assay,
            priority,
        )
        selected["global_patient_id"] = study + ":" + selected.patient_id
        if study == "pancan_pcawg_2020":
            known_alias = selected.patient_id.map(pcawg_aliases)
            selected["global_patient_id"] = known_alias.fillna(selected.global_patient_id)
        selected["panel_id"] = ""
        if assay == "TARGETED_HYBRID_CAPTURE":
            assert selected.patient_id.str.fullmatch(r"P-[0-9]+").all()
            selected["global_patient_id"] = "MSK:" + selected.patient_id
            matrix = read_table(directory / "data_gene_panel_matrix.txt")
            selected["panel_id"] = selected.sample_id.map(
                matrix.set_index("SAMPLE_ID").mutations
            ).str.upper()
            assert selected.panel_id.isin(panels.panel_id).all()
            assert (
                selected.set_index("sample_id")
                .panel_id.sort_index()
                .equals(live.set_index("sampleId").genePanelId.sort_index().rename("panel_id"))
            )
        sample_parts.append(selected[baseline_samples.columns.drop("retained_primary")])
        clinical["study_id"] = study
        clinical_audits.append(
            clinical[["study_id", "SAMPLE_ID", "PATIENT_ID", "ONCOTREE_CODE", "exclusion_reason"]]
        )

        source = directory / mutation_meta.get("data_filename", "data_mutations.txt")
        with source.open() as handle:
            skip = next(
                i for i, line in enumerate(handle) if line.strip() and not line.startswith("#")
            )
        parts, total_rows = [], 0
        # Read the complete MAF, retaining source data-record numbers before subsetting.
        for chunk in pd.read_csv(
            source, sep="\t", skiprows=skip, dtype=str, keep_default_na=False, chunksize=CHUNK_ROWS
        ):
            chunk["source_record_number"] = chunk.index + 1
            total_rows += len(chunk)
            part = chunk[chunk.Tumor_Sample_Barcode.isin(selected.sample_id)].copy()
            part["source_record_number"] = part.source_record_number.astype(str)
            parts.append(part)
        mutation = (
            pd.concat(parts, ignore_index=True)
            .apply(lambda col: col.str.strip())
            .replace({x: "" for x in MISSING_VALUES if x})
        )
        assert len(mutation) > 0
        for field in [
            "Transcript_ID",
            "HGVSc",
            "HGVSp",
            "HGVSp_Short",
            "Mutation_Status",
            "NCBI_Build",
        ]:
            if field not in mutation:
                mutation[field] = ""
        mutation["sample_id"] = mutation.Tumor_Sample_Barcode
        mutation = mutation.merge(
            selected[baseline_samples.columns.drop("retained_primary")],
            on="sample_id",
            validate="many_to_one",
        )
        mutation["source_file"] = str(source.relative_to(PROJECT_ROOT))
        mutation["raw_gene_symbol"] = mutation.Hugo_Symbol
        mutation["raw_entrez_gene_id"] = mutation.Entrez_Gene_Id
        mutation["raw_transcript_id"] = mutation.Transcript_ID
        mutation["chromosome"] = mutation.Chromosome
        mutation["entrez_gene_id"] = mutation.Entrez_Gene_Id
        symbol = mutation.Hugo_Symbol.where(
            mutation.Hugo_Symbol.isin(entrez_by_symbol.index), mutation.Hugo_Symbol.map(aliases)
        )
        mutation["gene_symbol"] = (
            mutation.Entrez_Gene_Id.map(symbol_by_entrez)
            .fillna(symbol)
            .fillna(mutation.Hugo_Symbol)
        )
        missing = ~mutation.entrez_gene_id.isin(symbol_by_entrez.index) & mutation.gene_symbol.isin(
            entrez_by_symbol.index
        )
        mutation.loc[missing, "entrez_gene_id"] = mutation.loc[missing, "gene_symbol"].map(
            entrez_by_symbol
        )
        mutation["identity_action"] = mutation.gene_symbol.eq(mutation.raw_gene_symbol).map(
            {True: "source_gene_identity_retained", False: "hgnc_name_normalized"}
        )
        mutation["variant_classification"] = mutation.Variant_Classification
        mutation["protein_change_raw"] = mutation.HGVSp_Short.where(
            ~mutation.HGVSp_Short.isin(MISSING_VALUES), mutation.HGVSp
        )
        allowed = {"SOMATIC", "SOMATIC_VS_POOL"} | (
            {"", "NA"} if assay in {"WES", "WGS"} else set()
        )
        reasons = pd.Series("", index=mutation.index)
        reasons = reasons.mask(
            ~mutation.variant_classification.isin(PROTEIN_CLASSES),
            "consequence_outside_protein_altering_classes",
        )
        reasons = reasons.mask(
            reasons.eq("") & ~mutation.Mutation_Status.str.upper().isin(allowed),
            "mutation_status_not_eligible",
        )
        identity = (
            mutation.Chromosome.ne("")
            & mutation.Start_Position.str.fullmatch(r"[1-9][0-9]*")
            & mutation.End_Position.str.fullmatch(r"[1-9][0-9]*")
            & ~(
                mutation.Reference_Allele.isin(["", "-"])
                & mutation.Tumor_Seq_Allele2.isin(["", "-"])
            )
        )
        reasons = reasons.mask(reasons.eq("") & ~identity, "invalid_genomic_event_identity")
        reasons = reasons.mask(
            reasons.eq("") & ~mutation.gene_symbol.isin(entrez_by_symbol.index),
            "gene_not_resolved_to_approved_hgnc",
        )
        expected = mutation.gene_symbol.map(chromosome_by_symbol)
        observed = mutation.chromosome.str.removeprefix("chr").replace({"M": "MT"})
        standard = {str(x) for x in range(1, 23)} | {"X", "Y", "MT"}
        conflict = expected.isin(standard) & observed.isin(standard) & expected.ne(observed)
        mutation.loc[conflict & reasons.eq(""), "identity_action"] = (
            "excluded_gene_identity_conflict"
        )
        reasons = reasons.mask(reasons.eq("") & conflict, "excluded_gene_identity_conflict")
        if assay == "TARGETED_HYBRID_CAPTURE":
            covered = (mutation.panel_id + "|" + mutation.gene_symbol).isin(panel_keys)
            reasons = reasons.mask(reasons.eq("") & ~covered, "gene_outside_sample_coding_panel")
        build = mutation.NCBI_Build.replace(
            {"": GENOME_BUILD, "37": GENOME_BUILD, "hg19": GENOME_BUILD, "b37": GENOME_BUILD}
        )
        assert build[reasons.eq("")].eq(GENOME_BUILD).all()
        mutation["genomic_event_id"] = (
            build
            + ":"
            + mutation.Chromosome
            + ":"
            + mutation.Start_Position
            + ":"
            + mutation.End_Position
            + ":"
            + mutation.Reference_Allele
            + ":"
            + mutation.Tumor_Seq_Allele2
        )
        normalized = {
            value: canonical_protein_change(value) for value in mutation.protein_change_raw.unique()
        }
        mutation["protein_change"] = mutation.protein_change_raw.map(lambda x: normalized[x][0])
        valid = mutation.protein_change_raw.map(
            lambda x: normalized[x][1]
        ) & mutation.variant_classification.ne("Splice_Site")
        mutation["protein_event_valid"] = valid.map({True: "true", False: "false"})
        mutation["event_id"] = (mutation.gene_symbol + " " + mutation.protein_change).where(
            valid, ""
        )
        retained = mutation[reasons.eq("")].copy()
        mutation["reason"] = reasons.mask(
            reasons.eq("") & ~valid, "protein_annotation_not_exact_or_splice_site"
        )
        exclusions.append(
            mutation.loc[
                mutation.reason.ne(""),
                [
                    "study_id",
                    "sample_id",
                    "source_file",
                    "source_record_number",
                    "gene_symbol",
                    "protein_change_raw",
                    "raw_transcript_id",
                    "reason",
                ],
            ]
        )
        mutation_parts.append(retained[baseline_mutations.columns.drop("retained_primary")])
        provenance.append(
            retained[
                [
                    "study_id",
                    "source_file",
                    "source_record_number",
                    "sample_id",
                    "gene_symbol",
                    "event_id",
                    "genomic_event_id",
                    "Transcript_ID",
                    "HGVSc",
                    "HGVSp",
                    "HGVSp_Short",
                    "protein_change_raw",
                    "NCBI_Build",
                ]
            ]
        )
        qc.append(
            {
                "study_id": study,
                "assay_class": assay,
                "archive_maf_records": total_rows,
                "selected_samples": len(selected),
                "selected_patients": selected.global_patient_id.nunique(),
                "selected_maf_records": len(mutation),
                "retained_records": len(retained),
                "excluded_records": int(reasons.ne("").sum()),
                "exact_protein_records": int(retained.protein_event_valid.eq("true").sum()),
                "missing_source_transcript": int(retained.raw_transcript_id.eq("").sum()),
                "selected_samples_without_protein_altering_mutations": len(
                    set(selected.sample_id) - set(retained.sample_id)
                ),
            }
        )
        new_study_rows.append(
            {
                "study_id": study,
                "assay_class": assay,
                "priority": priority,
                "filter_mode": "strict_oncotree_non_TCGA_GACA_CN"
                if study == "pancan_pcawg_2020"
                else "strict_oncotree",
                "source_url": f"https://www.cbioportal.org/study/summary?id={study}",
                "evidence_text": mutation_meta.get("profile_description", ""),
                "study_pmid": meta.get("pmid", ""),
                "overlap_group": "MSK_EGC" if assay == "TARGETED_HYBRID_CAPTURE" else study,
                "notes": "MSK50K priority 5; PCAWG priority 20 keeps existing OncoSG records for official donor aliases; existing priorities unchanged",
            }
        )
        print(qc[-1], flush=True)

    samples = pd.concat(sample_parts, ignore_index=True)
    samples.study_priority = samples.study_priority.astype(int)
    assert not samples.duplicated(["study_id", "sample_id"]).any()
    chosen = (
        samples[["global_patient_id", "study_id", "study_priority"]]
        .drop_duplicates()
        .sort_values(["global_patient_id", "study_priority", "study_id"])
        .drop_duplicates("global_patient_id")
        .set_index("global_patient_id")
        .study_id
    )
    samples["retained_primary"] = samples.study_id.eq(samples.global_patient_id.map(chosen)).map(
        {True: "true", False: "false"}
    )
    mutations = pd.concat(mutation_parts, ignore_index=True)
    mutations = mutations.merge(
        samples[["study_id", "sample_id", "retained_primary"]],
        on=["study_id", "sample_id"],
        validate="many_to_one",
    )
    assert not mutations.duplicated(["source_file", "source_record_number"]).any()
    primary = samples[samples.retained_primary.eq("true") & samples.study_id.ne("stad_tcga")]
    assert primary.groupby("global_patient_id").study_id.nunique().eq(1).all()
    # Frozen source normalization is unchanged; only the source-priority flag can change.
    old = mutations[mutations.study_id.isin(baseline_samples.study_id)].drop(
        columns="retained_primary"
    )
    pd.testing.assert_frame_equal(
        old.reset_index(drop=True),
        baseline_mutations.drop(columns="retained_primary").reset_index(drop=True),
    )
    samples[baseline_samples.columns].to_csv(
        OUTPUT / "01_sample_manifest.tsv", sep="\t", index=False
    )
    mutations[baseline_mutations.columns].to_csv(
        OUTPUT / "02_mutation_records.tsv.gz", sep="\t", index=False
    )
    panels.to_csv(OUTPUT / "03_panel_genes.tsv", sep="\t", index=False)
    pd.concat(exclusions).to_csv(OUTPUT / "04_new_record_exclusions.tsv.gz", sep="\t", index=False)
    pd.concat(
        [read_table(BASELINE / "05_study_manifest.tsv"), pd.DataFrame(new_study_rows)]
    ).to_csv(OUTPUT / "05_study_manifest.tsv", sep="\t", index=False)
    pd.concat(clinical_audits).to_csv(
        OUTPUT / "06_new_clinical_eligibility.tsv.gz", sep="\t", index=False
    )
    pd.concat(provenance).to_csv(OUTPUT / "07_new_source_hgvs.tsv.gz", sep="\t", index=False)
    pd.DataFrame(qc).to_csv(OUTPUT / "qc.tsv", sep="\t", index=False)
    overlap = (
        samples.groupby("global_patient_id").agg(n_studies=("study_id", "nunique")).reset_index()
    )
    samples.merge(overlap[overlap.n_studies.gt(1)], on="global_patient_id").to_csv(
        OUTPUT / "08_cross_study_overlap.tsv", sep="\t", index=False
    )
    metadata = {
        "status": "complete",
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "non_tcga_registered_studies": samples.loc[
            samples.study_id.ne("stad_tcga"), "study_id"
        ].nunique(),
        "non_tcga_primary_contributing_studies": primary.study_id.nunique(),
        "non_tcga_patients": primary.global_patient_id.nunique(),
        "non_tcga_samples": len(primary),
        "baseline_normalization_parity": "pass",
        "new_studies": qc,
        "genome_build": GENOME_BUILD,
        "memory_limit_gib": MEMORY_LIMIT_GIB,
        "deduplication": "Lowest study_priority, then study_id; all eligible samples of that patient in the chosen study.",
        "source_transcript_policy": "Source annotation retained; no transcript reselection in frequency calculation.",
        "unresolved_overlap": "Nonstandard/anonymous historical IDs and cross-institution donor aliases have no verified crosswalk; not merged speculatively.",
    }
    (OUTPUT / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    main()
