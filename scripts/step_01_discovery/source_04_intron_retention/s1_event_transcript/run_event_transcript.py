#!/usr/bin/env python3
# Biological logic | Retained introns | S1 Event and transcript interpretation
# Start from RI events admitted by S0 and evaluate their actual annotated isoforms.
# Keep expression support, GTEx classification and coding-template provenance separate.
# Preserve rejected or noncoding routes for inspection instead of manufacturing a
# peptide-producing ORF.

"""RI S1: actual annotated retained isoform admission and ORF provenance."""

from __future__ import annotations

import sys
from importlib import import_module
from pathlib import Path

STAGE_SCRIPT_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(STAGE_SCRIPT_ROOT))

contracts = import_module("01_contracts")
runtime = import_module("02_runtime")
biology = import_module("03_biology")
sys.path.insert(1, str(runtime.PROJECT_ROOT))
annotated = import_module("04_annotated_isoforms")
positive_expression = import_module("06_positive_expression")

STAGE_ID = "S1"
STAGE_DIRECTORY = "01_event_transcript"


def main() -> int:
    s0_root = runtime.stage_root("00_event_frequency")
    membership_path = s0_root / "05_ri_event_membership.tsv"
    current_run_id = runtime.run_id(STAGE_ID)
    root = runtime.stage_root(STAGE_DIRECTORY)
    runtime.start_stage(root, current_run_id, STAGE_ID)
    try:
        tables = annotated.build_s1_tables(
            runtime.read_tsv(membership_path),
            project_root=runtime.PROJECT_ROOT,
            s0_root=s0_root,
            biology=biology,
        )
        outputs = {
            "event_transcript_master": root / "01_event_transcript_master.tsv",
            "reference_projection": root / "02_reference_projection.tsv",
            "projection_audit": root / "03_projection_audit.tsv",
            "segment_provenance": root / "04_segment_provenance.tsv",
            "s1_qc": root / "05_qc.tsv",
            "isoform_admission": root / "06_isoform_admission.tsv",
            "isoform_study_expression": root / "07_isoform_study_expression.tsv",
            "positive_patient_expression": root / "08_positive_patient_expression.tsv",
        }
        runtime.write_tsv(
            outputs["event_transcript_master"],
            tables["master"],
            contracts.S1_MASTER_COLUMNS,
        )
        runtime.write_tsv(
            outputs["reference_projection"],
            tables["projection"],
            contracts.S1_PROJECTION_COLUMNS,
        )
        runtime.write_tsv(outputs["projection_audit"], tables["audit"], contracts.S1_AUDIT_COLUMNS)
        runtime.write_tsv(
            outputs["segment_provenance"],
            tables["segments"],
            contracts.S1_SEGMENT_COLUMNS,
        )
        runtime.write_tsv(outputs["s1_qc"], tables["qc"], contracts.QC_COLUMNS)
        runtime.write_tsv(
            outputs["isoform_admission"], tables["isoform_admission"], annotated.ADMISSION_COLUMNS
        )
        runtime.write_tsv(
            outputs["isoform_study_expression"],
            tables["isoform_study_expression"],
            annotated.STUDY_COLUMNS,
        )
        runtime.write_tsv(
            outputs["positive_patient_expression"],
            tables["positive_patient_expression"],
            positive_expression.PATIENT_COLUMNS,
        )
        if any(row["status"] != "pass" for row in tables["qc"]):
            raise RuntimeError("RI S1 blocking QC failed")
        runtime.finish_stage(
            root,
            current_run_id,
            STAGE_ID,
            {"s0_event_membership": membership_path, **tables["input_paths"]},
            outputs,
        )
        return 0
    except BaseException as error:
        runtime.fail_stage(root, current_run_id, STAGE_ID, error)
        raise


if __name__ == "__main__":
    raise SystemExit(main())
