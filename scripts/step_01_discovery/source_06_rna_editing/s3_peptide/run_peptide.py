#!/usr/bin/env python3
# Biological logic | RNA editing | S3 Peptide generation
# Generate paired windows around the edited codon for each successful S2 transcript model.
# Require the HLA-I and HLA-II length partitions to reconcile with the occurrence and
# exclusion audits.
# Only the HLA-I output is forwarded to S4.

"""Run self-contained Editing S3 HLA-I and HLA-II peptide generation."""

from __future__ import annotations

import importlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from functools import partial
from pathlib import Path

STAGE_ROOT = Path(__file__).resolve().parent
if str(STAGE_ROOT.parents[1]) not in sys.path:
    sys.path.insert(0, str(STAGE_ROOT.parents[1]))


def _local_module(filename: str, module_name: str):
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Editing S3 module: {filename}")
    return module


INPUT_DATA = _local_module("01_input_data.py", "source_06_rna_editing.s3_peptide.01_input_data")
GENERATION = _local_module(
    "02_peptide_generation.py",
    "source_06_rna_editing.s3_peptide.02_peptide_generation",
)
ANALYSIS = _local_module(
    "03_peptide_analysis.py", "source_06_rna_editing.s3_peptide.03_peptide_analysis"
)
QUALITY = _local_module(
    "04_quality_control.py", "source_06_rna_editing.s3_peptide.04_quality_control"
)
STAGE_OUTPUT = _local_module(
    "05_stage_output.py", "source_06_rna_editing.s3_peptide.05_stage_output"
)

# Public aliases retained for focused tests and interactive scientific review.
read_tsv = INPUT_DATA.read_tsv
translate_nt = GENERATION.translate_nt
generate_changed_peptides = GENERATION.generate_changed_peptides
generate_changed_peptides_with_audit = GENERATION.generate_changed_peptides_with_audit
build_s3_tables = ANALYSIS.build_s3_tables
PEPTIDE_MASTER_COLUMNS = ANALYSIS.PEPTIDE_MASTER_COLUMNS
OCCURRENCE_COLUMNS = ANALYSIS.OCCURRENCE_COLUMNS
EXCLUSION_COLUMNS = ANALYSIS.EXCLUSION_COLUMNS
PARTITION_COLUMNS = ANALYSIS.PARTITION_COLUMNS
QC_COLUMNS = ANALYSIS.QC_COLUMNS


def build_tables(contexts, hla_i_lengths, hla_ii_lengths, cores):
    """Process independent context partitions and restore native table ordering."""
    build = partial(
        ANALYSIS.build_s3_tables,
        hla_i_lengths=hla_i_lengths,
        hla_ii_lengths=hla_ii_lengths,
    )
    if cores == 1 or len(contexts) < 2:
        return build(contexts)

    chunk_size = (len(contexts) + cores - 1) // cores
    chunks = [contexts[start : start + chunk_size] for start in range(0, len(contexts), chunk_size)]
    tables = {name: [] for name in ("occurrence", "hla_ii_interface", "exclusion", "partition")}
    master = {}
    with ProcessPoolExecutor(max_workers=len(chunks)) as pool:
        for part in pool.map(build, chunks):
            for name, rows in tables.items():
                rows.extend(part[name])
            for row in part["peptide_master"]:
                key = row["source_id"], row["peptide_sequence"], row["peptide_length"]
                master.setdefault(key, row)
    tables["peptide_master"] = [master[key] for key in sorted(master)]
    return tables


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_editing_s3_{os.getpid()}"
    project_root = INPUT_DATA.project_root()
    stage_root = INPUT_DATA.output_root(project_root)
    STAGE_OUTPUT.begin_stage(stage_root, run_id)
    try:
        contexts, hla_i_lengths, hla_ii_lengths, input_paths = INPUT_DATA.load_inputs(project_root)
        cores = int(os.environ.get("EDITING_CORES", "1"))
        if cores < 1:
            raise ValueError("EDITING_CORES must be positive")
        tables = build_tables(
            contexts,
            hla_i_lengths,
            hla_ii_lengths,
            cores,
        )
        QUALITY.validate_tables(
            contexts,
            tables,
            hla_i_lengths,
            hla_ii_lengths,
        )
        qc_rows = QUALITY.build_qc_rows(
            contexts,
            tables,
            hla_i_lengths,
            hla_ii_lengths,
        )
        QUALITY.validate_qc_rows(qc_rows)
        outputs = STAGE_OUTPUT.publish_tables(stage_root, tables, qc_rows)

        passed_partitions = sum(
            row["generation_status"] == "generated" for row in tables["partition"]
        )
        counts = {
            "n_input": len(tables["partition"]),
            "n_pass": passed_partitions,
            "n_fail": len(tables["partition"]) - passed_partitions,
            "n_contexts": len(contexts),
            "n_hla_i_occurrences": len(tables["occurrence"]),
            "n_hla_ii_interface_occurrences": len(tables["hla_ii_interface"]),
            "n_unique_peptides": len(tables["peptide_master"]),
            "n_exclusions": len(tables["exclusion"]),
        }
        STAGE_OUTPUT.write_stage_evidence(
            project_root=project_root,
            stage_root=stage_root,
            run_id=run_id,
            started_at_epoch=started,
            input_paths=input_paths,
            output_artifacts=outputs,
            counts=counts,
        )
        STAGE_OUTPUT.complete_stage(stage_root, run_id)
    except Exception as error:
        STAGE_OUTPUT.fail_stage(stage_root, run_id, error)
        raise

    print(
        json.dumps(
            {
                "run_id": run_id,
                "status": "complete",
                **counts,
                "outputs": {key: str(path) for key, path in outputs.items()},
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
