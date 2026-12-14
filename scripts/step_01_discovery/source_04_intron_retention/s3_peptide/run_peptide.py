#!/usr/bin/env python3
# Biological logic | Retained introns | S3 Peptide generation
# Generate 8–11 aa peptides containing at least one codon to which retained intron
# bases contribute.
# Keep the original event, retained transcript and nucleotide position for every occurrence.
# Do not discard a native retained sequence solely because it matches a WT comparator.

"""RI S3: 8-11 aa windows overlapping codons encoded by retained intron."""

from __future__ import annotations

import sys
from importlib import import_module
from pathlib import Path

STAGE_SCRIPT_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(STAGE_SCRIPT_ROOT))

contracts = import_module("01_contracts")
runtime = import_module("02_runtime")
biology = import_module("03_biology")

STAGE_ID = "S3"
STAGE_DIRECTORY = "03_peptide"


def main() -> int:
    s2_root = runtime.stage_root("02_sequence_context")
    context_path = s2_root / "01_sequence_context_master.tsv"
    current_run_id = runtime.run_id(STAGE_ID)
    root = runtime.stage_root(STAGE_DIRECTORY)
    runtime.start_stage(root, current_run_id, STAGE_ID)
    try:
        tables = biology.build_s3_tables(runtime.read_tsv(context_path))
        outputs = {
            "peptide_master": root / "01_peptide_master.tsv",
            "peptide_occurrence": root / "02_peptide_occurrence.tsv",
            "peptide_exclusion": root / "03_peptide_exclusion.tsv",
            "s3_qc": root / "04_qc.tsv",
        }
        runtime.write_tsv(outputs["peptide_master"], tables["master"], contracts.S3_MASTER_COLUMNS)
        runtime.write_tsv(
            outputs["peptide_occurrence"],
            tables["occurrences"],
            contracts.S3_OCCURRENCE_COLUMNS,
        )
        runtime.write_tsv(
            outputs["peptide_exclusion"],
            tables["exclusions"],
            contracts.S3_EXCLUSION_COLUMNS,
        )
        runtime.write_tsv(outputs["s3_qc"], tables["qc"], contracts.QC_COLUMNS)
        if any(row["status"] != "pass" for row in tables["qc"]):
            raise RuntimeError("RI S3 blocking QC failed")
        runtime.finish_stage(
            root,
            current_run_id,
            STAGE_ID,
            {
                "s2_sequence_context": context_path,
            },
            outputs,
        )
        return 0
    except BaseException as error:
        runtime.fail_stage(root, current_run_id, STAGE_ID, error)
        raise


if __name__ == "__main__":
    raise SystemExit(main())
