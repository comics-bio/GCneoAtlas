# Biological logic | Shared discovery methods
# Resolve the junction references by their biological identifiers and map fine GTEx tissues to
# the designated parent groups.
# Apply the 1% positive-sample-rate threshold by parent tissue, with Testis flagged
# and stomach included in exclusion.
# Keep these groups separate from the TAA expression classification.

"""Shared junction input paths, reference identifiers and GTEx parent-tissue rules."""

from pathlib import Path
import pandas as pd

# Parameters
ROOT = Path(__file__).resolve().parents[3]
INPUTS = {
    "paired_sample_manifest": "data/paired_samples.tsv",
    "star_sj_root": "/opt/gcneo/data/Bulk_RNAseq_Data/STAR_Align_SJ",
    "rsem_gene_root": "/opt/gcneo/data/RSEM_matrix",
    "source_clinical_metadata": "/opt/gcneo/data/Bulk_RNAseq_Data/STAR_align_bam/StringTie2_Golden_dt.txt",
    "gtexv2_unique_manifest": "data/gtex_junctions/09_public_download_manifest.tsv",
    "gtexv2_unique_root": "data/gtex_junctions/public_inputs",
    "gtexv2_sample_scope": "data/gtex_junctions/primary_tissue_background/02_primary_sample_scope.tsv",
}
REFERENCES = {
    "gencode_v49_primary_comprehensive_gtf": "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.primary_assembly.annotation.gtf",
    "grch38_primary_assembly_fasta": "/opt/gcneo/data/refdata/gencode_ref_v49/GRCh38.primary_assembly.genome.fa",
    "gencode_v49_protein_coding_translation": "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.pc_translations.fa",
    "uniprot_canonical_human": "/opt/gcneo/data/refdata/Uniprot/UP000005640_9606.fasta",
    "uniprot_additional_human_isoforms": "/opt/gcneo/data/refdata/Uniprot/UP000005640_9606_additional.fasta.gz",
    "gtex_v11_junction_matrix": "/opt/gcneo/data/GTEx/junctions/GTEx_Analysis_2025-08-22_v11_STARv2.7.11b_junctions.gct.gz",
    "gtex_v11_sample_attributes": "/opt/gcneo/data/GTEx/GTEx_Analysis_v11_Annotations_SampleAttributesDS.txt",
    "maxquant_standard_contaminants": "data/contaminants.fasta",
}
# GTEx detail, expected metadata parent and analysis parent.
TISSUES = [
    ("Adipose - Subcutaneous", "Adipose Tissue", "Adipose Tissue"),
    ("Adipose - Visceral (Omentum)", "Adipose Tissue", "Adipose Tissue"),
    ("Adrenal Gland", "Adrenal Gland", "Adrenal Gland"),
    ("Artery - Aorta", "Blood Vessel", "Artery"),
    ("Artery - Coronary", "Blood Vessel", "Artery"),
    ("Artery - Tibial", "Blood Vessel", "Artery"),
    ("Bladder", "Bladder", "Bladder"),
    ("Bone Marrow", "Bone Marrow", "Bone Marrow"),
    ("Brain - Amygdala", "Brain", "Brain"),
    ("Brain - Anterior cingulate cortex (BA24)", "Brain", "Brain"),
    ("Brain - Caudate (basal ganglia)", "Brain", "Brain"),
    ("Brain - Cerebellar Hemisphere", "Brain", "Brain"),
    ("Brain - Cerebellum", "Brain", "Brain"),
    ("Brain - Cortex", "Brain", "Brain"),
    ("Brain - Frontal Cortex (BA9)", "Brain", "Brain"),
    ("Brain - Hippocampus", "Brain", "Brain"),
    ("Brain - Hypothalamus", "Brain", "Brain"),
    ("Brain - Nucleus accumbens (basal ganglia)", "Brain", "Brain"),
    ("Brain - Putamen (basal ganglia)", "Brain", "Brain"),
    ("Brain - Spinal cord (cervical c-1)", "Brain", "Brain"),
    ("Brain - Substantia nigra", "Brain", "Brain"),
    ("Breast - Mammary Tissue", "Breast", "Breast"),
    ("Cells - Cultured fibroblasts", "Skin", "Cells - Cultured fibroblasts"),
    ("Cells - EBV-transformed lymphocytes", "Blood", "Cells - EBV-transformed lymphocytes"),
    ("Cervix - Ectocervix", "Cervix Uteri", "Cervix Uteri"),
    ("Cervix - Endocervix", "Cervix Uteri", "Cervix Uteri"),
    ("Colon - Sigmoid", "Colon", "Colon"),
    ("Colon - Transverse", "Colon", "Colon"),
    ("Colon - Transverse - Mixed Cell", "Colon", "Colon"),
    ("Colon - Transverse - Mucosa", "Colon", "Colon"),
    ("Colon - Transverse - Muscularis", "Colon", "Colon"),
    ("Esophagus - Gastroesophageal Junction", "Esophagus", "Esophagus"),
    ("Esophagus - Mucosa", "Esophagus", "Esophagus"),
    ("Esophagus - Muscularis", "Esophagus", "Esophagus"),
    ("Fallopian Tube", "Fallopian Tube", "Fallopian Tube"),
    ("Heart - Atrial Appendage", "Heart", "Heart"),
    ("Heart - Left Ventricle", "Heart", "Heart"),
    ("Kidney - Cortex", "Kidney", "Kidney"),
    ("Kidney - Medulla", "Kidney", "Kidney"),
    ("Liver", "Liver", "Liver"),
    ("Liver - Hepatocyte", "Liver", "Liver"),
    ("Liver - Mixed Cell", "Liver", "Liver"),
    ("Liver - Portal Tract", "Liver", "Liver"),
    ("Lung", "Lung", "Lung"),
    ("Minor Salivary Gland", "Salivary Gland", "Salivary Gland"),
    ("Muscle - Skeletal", "Muscle", "Muscle"),
    ("Nerve - Tibial", "Nerve", "Nerve"),
    ("Ovary", "Ovary", "Ovary"),
    ("Pancreas", "Pancreas", "Pancreas"),
    ("Pancreas - Acini", "Pancreas", "Pancreas"),
    ("Pancreas - Islets", "Pancreas", "Pancreas"),
    ("Pancreas - Mixed Cell", "Pancreas", "Pancreas"),
    ("Pituitary", "Pituitary", "Pituitary"),
    ("Prostate", "Prostate", "Prostate"),
    ("Skin - Not Sun Exposed (Suprapubic)", "Skin", "Skin"),
    ("Skin - Sun Exposed (Lower leg)", "Skin", "Skin"),
    ("Small Intestine - Terminal Ileum", "Small Intestine", "Small Intestine"),
    ("Small Intestine - Terminal Ileum - Lymphoid Aggregate", "Small Intestine", "Small Intestine"),
    ("Small Intestine - Terminal Ileum - Mixed Cell", "Small Intestine", "Small Intestine"),
    ("Spleen", "Spleen", "Spleen"),
    ("Stomach", "Stomach", "Stomach"),
    ("Stomach - Mixed Cell", "Stomach", "Stomach"),
    ("Stomach - Mucosa", "Stomach", "Stomach"),
    ("Stomach - Muscularis", "Stomach", "Stomach"),
    ("Testis", "Testis", "Testis"),
    ("Thyroid", "Thyroid", "Thyroid"),
    ("Uterus", "Uterus", "Uterus"),
    ("Vagina", "Vagina", "Vagina"),
    ("Whole Blood", "Blood", "Whole Blood"),
]


def source_files():
    return pd.DataFrame(
        [
            dict(source_id=k, absolute_path=str(ROOT / v), read_only="true")
            for k, v in INPUTS.items()
        ]
    )


def reference_files():
    return pd.DataFrame(
        [dict(reference_id=k, absolute_path=str(ROOT / v)) for k, v in REFERENCES.items()]
    )


def tissue_policy():
    rows = []
    for detail, expected, parent in TISSUES:
        flag_only = parent == "Testis"
        rows.append(
            dict(
                source_tissue=detail,
                expected_metadata_parent_tissue=expected,
                parent_tissue=parent,
                positive_samples_to_exclude="not_applicable_use_PSR",
                action="flag_only" if flag_only else "exclude",
                flag_field="immune_privileged_expression_flag" if flag_only else "none",
                positive_sample_rate_to_exclude="0.01",
            )
        )
    return pd.DataFrame(rows)
