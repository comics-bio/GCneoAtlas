#!/usr/bin/env python3
# Biological logic | RNA editing | S4 Reference and risk assessment
# Evaluate edited 8–11mers against their full WT protein, canonical and additional UniProt
# sequences and GENCODE translations.
# Carry exact-match reasons back to each source occurrence.
# A retained sequence remains a candidate whose editing origin and presentation
# require independent evidence.

"""Run self-contained Editing S4 exact human-proteome risk annotation."""

from __future__ import annotations

import importlib
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
GENCODE_TRANSLATION_FASTA = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.pc_translations.fa"
)
GENCODE_TRANSLATION_ENV = "EDITING_GENCODE_TRANSLATION_FASTA"

STAGE_ROOT = Path(__file__).resolve().parent
if str(STAGE_ROOT.parents[1]) not in sys.path:
    sys.path.insert(0, str(STAGE_ROOT.parents[1]))


def _local_module(filename: str, module_name: str):
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Editing S4 module: {filename}")
    return module


INPUT_DATA = _local_module(
    "01_input_data.py", "source_06_rna_editing.s4_risk_annotation.01_input_data"
)
SCREEN = _local_module(
    "02_exact_match_screen.py",
    "source_06_rna_editing.s4_risk_annotation.02_exact_match_screen",
)
ANALYSIS = _local_module(
    "03_risk_analysis.py", "source_06_rna_editing.s4_risk_annotation.03_risk_analysis"
)
QUALITY = _local_module(
    "04_quality_control.py",
    "source_06_rna_editing.s4_risk_annotation.04_quality_control",
)
STAGE_OUTPUT = _local_module(
    "05_stage_output.py", "source_06_rna_editing.s4_risk_annotation.05_stage_output"
)

# Public aliases retained for focused tests and interactive scientific review.
exact_self_matches = SCREEN.exact_self_matches
index_exact_self_matches = SCREEN.index_exact_self_matches
build_risk_tables = ANALYSIS.build_risk_tables
RISK_COLUMNS = ANALYSIS.RISK_COLUMNS
MEMBERSHIP_COLUMNS = ANALYSIS.MEMBERSHIP_COLUMNS
QC_COLUMNS = QUALITY.QC_COLUMNS


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_editing_s4_{os.getpid()}"
    project_root = INPUT_DATA.project_root()
    stage_root = INPUT_DATA.output_root(project_root)
    STAGE_OUTPUT.begin_stage(stage_root, run_id)
    try:
        occurrences, proteome, input_paths, reference_stats = INPUT_DATA.load_inputs(project_root)
        if reference_stats["n_proteome_records"] != len(proteome):
            raise RuntimeError("Editing S4 proteome-record count does not close")
        cores = int(os.environ.get("EDITING_CORES", "1"))
        if cores < 1:
            raise ValueError("EDITING_CORES must be positive")
        risk, membership = ANALYSIS.build_risk_tables(occurrences, proteome, cores=cores)
        gencode_path = Path(os.environ.get(GENCODE_TRANSLATION_ENV, str(GENCODE_TRANSLATION_FASTA)))
        if not gencode_path.is_file():
            raise FileNotFoundError(gencode_path)
        input_paths["gencode_ALL_translation_fasta"] = gencode_path
        reached = {
            row["peptide_sequence"]
            for row in membership
            if row["candidate_membership_status"] == "included"
        }
        gencode_matches, n_gencode_records = SCREEN.screen_gencode_translations(
            reached, gencode_path
        )
        ANALYSIS.apply_gencode_filter(risk, membership, gencode_matches)
        QUALITY.validate_tables(occurrences, risk, membership)
        qc_rows = QUALITY.build_qc_rows(occurrences, membership)
        qc_rows.append(
            dict(
                source_id="Editing",
                stage_id="S4",
                check_id="gencode_ALL_exact_AA_coverage"
                if reached
                else "no_gencode_query_peptides",
                status="pass",
                observed_value=n_gencode_records,
                detail=(
                    f"ALL records; I/L distinct; queried_peptides={len(reached)}; no gene, biotype or expression exemption"
                    if reached
                    else "no peptide reached the GENCODE exact-match screen"
                ),
            )
        )
        QUALITY.validate_qc_rows(qc_rows)
        outputs = STAGE_OUTPUT.publish_tables(
            stage_root,
            risk,
            membership,
            qc_rows,
        )

        n_included = sum(row["candidate_membership_status"] == "included" for row in membership)
        n_excluded = sum(row["candidate_membership_status"] == "excluded" for row in membership)
        counts = {
            "n_input_occurrences": len(occurrences),
            "n_unique_candidate_memberships": len(membership),
            "n_pass": n_included,
            "n_fail": n_excluded,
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

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
