#!/usr/bin/env python3
# Biological logic | Retained introns | S2 Sequence reconstruction
# Reconstruct coding contexts from S1 projections and preserve the evidence for the
# supported translation route.
# Separate coding retention from untranslated or failed models and report frame, termination and
# NMD risk before any peptide windows are generated.

"""RI S2: annotated-start ORF, frame, PTC/NMD and canonical context table."""

from __future__ import annotations

import sys
from importlib import import_module
from pathlib import Path

STAGE_SCRIPT_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(STAGE_SCRIPT_ROOT))

contracts = import_module("01_contracts")
runtime = import_module("02_runtime")
biology = import_module("03_biology")
annotated = import_module("04_annotated_context")

STAGE_ID = "S2"
STAGE_DIRECTORY = "02_sequence_context"
SEGMENT_COLUMNS = (
    "source_id",
    "event_id",
    "reconstruction_id",
    "transcript_id",
    "sequence_role",
    "segment_index_1based",
    "segment_feature",
    "genomic_start_1based",
    "genomic_end_1based",
    "strand",
    "transcript_start0",
    "transcript_end0",
    "segment_length_nt",
    "coordinate_convention",
)


def main() -> int:
    s1_root = runtime.stage_root("01_event_transcript")
    projection_path = s1_root / "02_reference_projection.tsv"
    current_run_id = runtime.run_id(STAGE_ID)
    root = runtime.stage_root(STAGE_DIRECTORY)
    runtime.start_stage(root, current_run_id, STAGE_ID)
    try:
        tables = annotated.build_s2_tables(runtime.read_tsv(projection_path), biology)
        outputs = {
            "sequence_context_master": root / "01_sequence_context_master.tsv",
            "context_exclusion": root / "02_context_exclusion.tsv",
            "segment_provenance": root / "03_segment_provenance.tsv",
            "s2_qc": root / "04_qc.tsv",
            "ri_orf_audit": root / "05_ri_orf_audit.tsv",
        }
        runtime.write_tsv(
            outputs["sequence_context_master"],
            tables["contexts"],
            contracts.S2_CONTEXT_COLUMNS,
        )
        runtime.write_tsv(
            outputs["context_exclusion"],
            tables["exclusions"],
            contracts.S2_EXCLUSION_COLUMNS,
        )
        runtime.write_tsv(outputs["segment_provenance"], tables["segments"], SEGMENT_COLUMNS)
        runtime.write_tsv(outputs["s2_qc"], tables["qc"], contracts.QC_COLUMNS)
        runtime.write_tsv(outputs["ri_orf_audit"], tables["orf_audit"], annotated.ORF_AUDIT_COLUMNS)
        if any(row["status"] != "pass" for row in tables["qc"]):
            raise RuntimeError("RI S2 blocking QC failed")
        runtime.finish_stage(
            root,
            current_run_id,
            STAGE_ID,
            {
                "s1_reference_projection": projection_path,
                "genome_fasta": biology.GENOME_FASTA_PATH,
                "coding_template_protein_fasta": biology.PROTEIN_FASTA_PATH,
            },
            outputs,
        )
        return 0
    except BaseException as error:
        runtime.fail_stage(root, current_run_id, STAGE_ID, error)
        raise


if __name__ == "__main__":
    raise SystemExit(main())
