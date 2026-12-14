# Biological logic | Gene fusions | S0 Event frequency
# Associate each study with its caller event, junction and peptide tables and its own
# eligibility records.
# Resolve these inputs within one cohort namespace.
# A fusion identifier reused by another study must never retrieve that other study's sequence.

"""Enumerate Fusion caller tables in the original study namespaces."""

from pathlib import Path

# Parameters
CALLER_ROOT = Path("/opt/gcneo/data/Bulk_RNAseq_Data/03_fusion")
COHORTS = [
    ("study_03", "public", "RNA_fusion_public_study_03", "00_manifest/tumor_normal_pairs.tsv"),
    ("study_04", "public", "RNA_fusion_public_study_04", "00_manifest/tumor_normal_pairs.tsv"),
    ("study_06", "public", "RNA_fusion_public_study_06", "00_manifest/tumor_normal_pairs.tsv"),
    ("study_07", "public", "RNA_fusion_public_study_07", "00_manifest/tumor_normal_pairs.tsv"),
    ("study_08", "public", "RNA_fusion_public_study_08", "00_manifest/tumor_normal_pairs.tsv"),
    ("study_09", "public", "RNA_fusion_public_study_09", "00_manifest/tumor_normal_pairs.tsv"),
    ("study_10", "public", "RNA_fusion_public_study_10", "00_manifest/tumor_normal_pairs.tsv"),
    (
        "COmics",
        "in-house",
        "RNA_fusion_public_COmics_pilot",
        "manifests/COmics_full_paired_manifest.tsv",
    ),
]
CALLER_TABLES = {
    "event_master": "02_fusion_event_filter/tumor_specific_fusion_event_master.tsv",
    "junction_master": "03_junction_peptide/fusion_junction_peptide_master.tsv",
    "epitope_master": "04_epitope_generation/fusion_junction_epitope_preMHC_master.tsv",
    "canonicalization_audit": "02_fusion_event_filter/fusion_event_canonicalization_audit.tsv",
}


def cohort_inputs():
    rows = []
    for study, source_type, directory, eligibility in COHORTS:
        root = CALLER_ROOT / directory
        files = {field: str(root / name) for field, name in CALLER_TABLES.items()}
        rows.append(
            dict(
                cohort_id=study,
                source_type=source_type,
                cohort_root=str(root),
                eligibility_manifest=str(root / eligibility),
                **files,
            )
        )
    return rows
