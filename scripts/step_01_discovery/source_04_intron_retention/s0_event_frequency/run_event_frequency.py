#!/usr/bin/env python3
# Biological logic | Retained introns | S0 Event frequency
# Run the count-first RI analysis for the selected studies.
# Preserve study-specific counts, the complete paired roster and the positive sample map
# alongside pooled membership.
# S1 needs each positive patient linked to the exact event for expression assessment.

"""RI S0: study-specific TSAS discovery and pooled patient frequency."""

from __future__ import annotations

import os
import sys
from importlib import import_module
from pathlib import Path

STAGE_SCRIPT_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(STAGE_SCRIPT_ROOT))

contracts = import_module("01_contracts")
runtime = import_module("02_runtime")
biology = import_module("03_biology")
count_first = import_module("04_count_first")

# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S0"
STAGE_DIRECTORY = "00_event_frequency"
DEFAULT_STUDIES = "03,04,06,07,08,09,10,COmics"
DEFAULT_PAN_COHORT_ID = "GC_GEJC_376"
# =============================================================================


def main() -> int:
    studies = tuple(
        value.strip()
        for value in os.environ.get("RI_PIPELINE_STUDIES", DEFAULT_STUDIES).split(",")
        if value.strip()
    )
    pan_cohort_id = os.environ.get("RI_PIPELINE_PAN_COHORT_ID", DEFAULT_PAN_COHORT_ID)
    current_run_id = runtime.run_id(STAGE_ID)
    root = runtime.stage_root(STAGE_DIRECTORY)
    runtime.start_stage(root, current_run_id, STAGE_ID)
    try:
        tables = count_first.build_s0_tables(studies, pan_cohort_id)
        outputs = {
            "ri_source_record": root / "01_ri_source_record.tsv",
            "ri_patient_evidence": root / "02_ri_patient_evidence.tsv",
            "ri_study_tsas": root / "03_ri_study_tsas.tsv",
            "ri_event_frequency": root / "04_ri_event_frequency.tsv",
            "ri_event_membership": root / "05_ri_event_membership.tsv",
            "s0_qc": root / "06_qc.tsv",
            "ri_positive_sample_mapping": root / "07_ri_positive_sample_mapping.tsv",
            "ri_sample_pair_manifest": root / "08_ri_sample_pair_manifest.tsv",
            "ri_normal_na_expression_evidence": (root / "09_ri_normal_na_expression_evidence.tsv"),
        }
        runtime.write_tsv(
            outputs["ri_source_record"],
            tables["source_records"],
            tuple(tables["source_records"][0]),
        )
        runtime.write_tsv(
            outputs["ri_patient_evidence"],
            tables["patient_evidence"],
            contracts.S0_PATIENT_EVIDENCE_COLUMNS,
        )
        runtime.write_tsv(
            outputs["ri_study_tsas"],
            tables["study_tsas"],
            contracts.S0_STUDY_TSAS_COLUMNS,
        )
        runtime.write_tsv(
            outputs["ri_event_frequency"],
            tables["event_frequency"],
            tuple(tables["event_frequency"][0]),
        )
        runtime.write_tsv(
            outputs["ri_event_membership"],
            tables["event_membership"],
            contracts.S0_MEMBERSHIP_COLUMNS,
        )
        runtime.write_tsv(outputs["s0_qc"], tables["qc"], contracts.QC_COLUMNS)
        runtime.write_tsv(
            outputs["ri_positive_sample_mapping"],
            tables["positive_sample_mapping"],
            contracts.S0_POSITIVE_SAMPLE_MAPPING_COLUMNS,
        )
        runtime.write_tsv(
            outputs["ri_sample_pair_manifest"],
            tables["sample_pairs"],
            contracts.S0_SAMPLE_PAIR_COLUMNS,
        )
        runtime.write_tsv(
            outputs["ri_normal_na_expression_evidence"],
            tables["normal_na_expression_evidence"],
            contracts.S0_NORMAL_NA_EXPRESSION_COLUMNS,
        )
        if any(row["status"] != "pass" for row in tables["qc"]):
            raise RuntimeError("RI S0 blocking QC failed")

        input_artifacts = {"formal_pair_manifest": biology.FORMAL_PAIR_MANIFEST}
        for row in tables["sample_pairs"]:
            study = str(row["study"])
            patient = str(row["patient_id"])
            input_artifacts[f"{study}_{patient}_tumor_rsem"] = Path(
                str(row["tumor_rsem_gene_path"])
            )
            input_artifacts[f"{study}_{patient}_normal_rsem"] = Path(
                str(row["normal_rsem_gene_path"])
            )
        for study in studies:
            normalized = biology.normalize_study(study)
            study_root = biology.study_input_root(normalized)
            for artifact, filename in (
                ("mats", "RI.MATS.JC.txt"),
                ("b1", "b1.txt"),
                ("b2", "b2.txt"),
                ("novel_junction", "fromGTF.novelJunction.RI.txt"),
                ("novel_splice_site", "fromGTF.novelSpliceSite.RI.txt"),
            ):
                input_artifacts[f"{normalized}_{artifact}"] = study_root / filename
        runtime.finish_stage(
            root,
            current_run_id,
            STAGE_ID,
            input_artifacts,
            outputs,
        )
        return 0
    except BaseException as error:
        runtime.fail_stage(root, current_run_id, STAGE_ID, error)
        raise


if __name__ == "__main__":
    raise SystemExit(main())
