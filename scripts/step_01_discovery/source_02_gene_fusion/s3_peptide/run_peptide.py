#!/usr/bin/env python3
# Biological logic | Gene fusions | S3 Peptide generation
# Enumerate junction-spanning windows of 8–11 aa for HLA-I and 13–25 aa for the HLA-II interface.
# Record the overlap mechanism and original coding context for every occurrence.
# The HLA-I self screen uses only its designated length class.

"""Run Fusion S3 junction-spanning HLA-I and HLA-II peptide generation."""

from __future__ import annotations

from pathlib import Path
import importlib
import json
import os
import sys
import time
from datetime import datetime, timezone


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S3"
S2_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/02_sequence_context")
OUTPUT_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/03_peptide")
# HLA-I/HLA-II lengths and the Fusion WT-control policy are visible in
# 03_peptide_analysis.py because they define the biological calculation.
# =============================================================================


STAGE_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = STAGE_ROOT.parents[3]


def _load_local(filename: str, module_name: str):
    """Load one same-directory numbered script under a source-specific name."""
    if module_name in sys.modules:
        return sys.modules[module_name]
    source_root = STAGE_ROOT.parent
    if str(source_root) not in sys.path:
        sys.path.insert(0, str(source_root))
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Fusion S3 module for {filename}")
    return module


INPUT_DATA = _load_local("02_input_data.py", "s3_peptide.02_input_data")
ANALYSIS = _load_local("03_peptide_analysis.py", "s3_peptide.03_peptide_analysis")
STAGE_OUTPUT = _load_local("04_stage_output.py", "s3_peptide.04_stage_output")

# Compatibility exports used by formal biological-boundary tests.
CONTEXT_KEY_COLUMNS = ANALYSIS.CONTEXT_KEY_COLUMNS
CONTEXT_LINEAGE_COLUMNS = ANALYSIS.CONTEXT_LINEAGE_COLUMNS
PEPTIDE_MASTER_COLUMNS = ANALYSIS.PEPTIDE_MASTER_COLUMNS
OCCURRENCE_COLUMNS = ANALYSIS.OCCURRENCE_COLUMNS
EXCLUSION_COLUMNS = ANALYSIS.EXCLUSION_COLUMNS
QC_COLUMNS = ANALYSIS.QC_COLUMNS
CONTEXT_PARTITION_COLUMNS = ANALYSIS.CONTEXT_PARTITION_COLUMNS
HLA_I_LENGTHS = ANALYSIS.HLA_I_LENGTHS
HLA_II_LENGTHS = ANALYSIS.HLA_II_LENGTHS
WT_CONTROL_POLICY = ANALYSIS.WT_CONTROL_POLICY
generate_junction_peptides = ANALYSIS.PEPTIDE_WINDOWS.generate_junction_peptides
build_tables = ANALYSIS.build_tables
read_tsv = INPUT_DATA.read_tsv
write_tsv_atomic = STAGE_OUTPUT.write_tsv_atomic


def input_paths() -> dict[str, Path]:
    """Return the unchanged three-file S3 input contract."""
    s2_root = PROJECT_ROOT / S2_ROOT_REL
    return {
        "s2_sequence_context_master": s2_root / "01_sequence_context_master.tsv",
        "s2_context_source_map": s2_root / "04_context_source_map.tsv",
        "s2_done": s2_root / ".done",
    }


def output_paths() -> dict[str, Path]:
    """Return the unchanged five-table S3 output contract."""
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    return {
        "peptide_master": stage_root / "01_peptide_master.tsv",
        "peptide_occurrence": stage_root / "02_peptide_occurrence.tsv",
        "peptide_exclusion_audit": stage_root / "03_peptide_exclusion_audit.tsv",
        "s3_qc": stage_root / "04_qc.tsv",
        "context_partition_audit": stage_root / "05_context_partition_audit.tsv",
    }


def main() -> int:
    """Validate S2, build S3 tables, then atomically publish the stage."""
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + (f"_fusion_{os.getpid()}")
    s2_root = PROJECT_ROOT / S2_ROOT_REL
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    inputs = input_paths()
    outputs = output_paths()

    # Complete all read-only admission and biological checks before changing
    # the formal S3 output state.
    INPUT_DATA.validate_s2_completion(
        s2_root,
        PROJECT_ROOT,
        {
            "sequence_context_master": inputs["s2_sequence_context_master"],
            "context_source_map": inputs["s2_context_source_map"],
        },
    )
    contexts = read_tsv(inputs["s2_sequence_context_master"])
    source_map = read_tsv(inputs["s2_context_source_map"])
    master, occurrences, exclusions, context_partition, qc = build_tables(
        contexts,
        source_map,
    )
    tables = {
        "peptide_master": master,
        "peptide_occurrence": occurrences,
        "peptide_exclusion_audit": exclusions,
        "s3_qc": qc,
        "context_partition_audit": context_partition,
    }
    columns = {
        "peptide_master": PEPTIDE_MASTER_COLUMNS,
        "peptide_occurrence": OCCURRENCE_COLUMNS,
        "peptide_exclusion_audit": EXCLUSION_COLUMNS,
        "s3_qc": QC_COLUMNS,
        "context_partition_audit": CONTEXT_PARTITION_COLUMNS,
    }
    STAGE_OUTPUT.validate_output_contracts(PROJECT_ROOT, tables, columns)
    if any(row["status"] == "fail" for row in qc):
        raise RuntimeError("Fusion S3 blocking QC failed")

    state = STAGE_OUTPUT.start_stage(stage_root, run_id)
    try:
        for artifact_id in (
            "peptide_master",
            "peptide_occurrence",
            "peptide_exclusion_audit",
            "s3_qc",
            "context_partition_audit",
        ):
            write_tsv_atomic(
                outputs[artifact_id],
                tables[artifact_id],
                columns[artifact_id],
            )
        STAGE_OUTPUT.write_stage_evidence(
            project_root=PROJECT_ROOT,
            stage_root=stage_root,
            run_id=run_id,
            started_at_epoch=started,
            input_paths=inputs,
            output_paths=outputs,
            counts={
                "n_input": len(contexts),
                "n_unique_peptides": len(master),
                "n_peptide_occurrences": len(occurrences),
                "n_context_length_partitions": len(context_partition),
                "n_fail": len(exclusions),
            },
            count_flow=[
                {
                    "run_id": run_id,
                    "source_id": "Fusion",
                    "stage_id": STAGE_ID,
                    "step_order": order,
                    "step_id": step_id,
                    "record_count": count,
                }
                for order, step_id, count in (
                    (1, "formal_sequence_contexts", len(contexts)),
                    (2, "junction_peptide_occurrences", len(occurrences)),
                    (3, "unique_peptide_sequences", len(master)),
                    (
                        4,
                        "context_requested_length_partitions",
                        len(context_partition),
                    ),
                    (5, "explicit_peptide_exclusions", len(exclusions)),
                )
            ],
        )
        STAGE_OUTPUT.complete_stage(state)
    except BaseException as error:
        STAGE_OUTPUT.fail_stage(state, error)
        raise

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
