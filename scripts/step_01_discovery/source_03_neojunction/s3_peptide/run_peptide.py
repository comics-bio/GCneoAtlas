#!/usr/bin/env python3
# Biological logic | Neojunctions | S3 Peptide generation
# Generate both peptide length classes and retain the physical-junction flag
# alongside the peptide origin.
# Check the transcript-level requirement for a junction-spanning 8–11mer.
# HLA-II candidates remain a separate interface and do not enter the HLA-I prediction list.

"""Splicing S3: one-click junction-region HLA-I/HLA-II peptide generation."""

from __future__ import annotations

from pathlib import Path
import json
import os
import sys
import time
from datetime import datetime, timezone
from importlib import import_module


# ======================== PARAMETERS ========================
STAGE_ID = "S3"
S2_ROOT_REL = Path("02_publication_mainline/03_splicing/02_output/02_sequence_context")
OUTPUT_ROOT_REL = Path("02_publication_mainline/03_splicing/02_output/03_peptide")
# ============================================================


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[3]
LOCAL_MODULE_NAMES = (
    "01_io",
    "02_peptide_generation",
    "03_tables",
    "04_contracts",
    "05_runtime",
)
for module_name in LOCAL_MODULE_NAMES:
    loaded = sys.modules.get(module_name)
    loaded_path = Path(getattr(loaded, "__file__", "")).resolve() if loaded else None
    if loaded_path is not None and loaded_path.parent != SCRIPT_DIR:
        sys.modules.pop(module_name, None)
if str(SCRIPT_DIR) in sys.path:
    sys.path.remove(str(SCRIPT_DIR))
sys.path.insert(0, str(SCRIPT_DIR))

_io = import_module("01_io")
_tables = import_module("03_tables")
_contracts = import_module("04_contracts")
_runtime = import_module("05_runtime")

read_tsv = _io.read_tsv
write_tsv_atomic = _io.write_tsv_atomic
build_s3_peptide_tables = _tables.build_s3_peptide_tables
ContractRegistry = _contracts.ContractRegistry
StageRunState = _runtime.StageRunState
admit_s3_inputs = _runtime.admit_s3_inputs
write_stage_evidence = _runtime.write_stage_evidence


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_splicing_{os.getpid()}"
    s2_root = PROJECT_ROOT / S2_ROOT_REL
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    inputs = {
        "s2_sequence_context": s2_root / "01_sequence_context_master.tsv",
        "s2_done": s2_root / ".done",
    }
    outputs = {
        "peptide_master": stage_root / "01_peptide_master.tsv",
        "peptide_occurrence": stage_root / "02_peptide_occurrence.tsv",
        "peptide_exclusion_audit": stage_root / "03_peptide_exclusion_audit.tsv",
        "s3_qc": stage_root / "04_qc.tsv",
        "hla_ii_peptide_interface": stage_root / "05_hla_ii_peptide_interface.tsv",
    }

    with StageRunState(stage_root, run_id, STAGE_ID) as state:
        (stage_root / "logs").mkdir(exist_ok=True)

        def log(message):
            line = f"[{datetime.now(timezone.utc).isoformat()}] S3 {message}"
            print(line, flush=True)
            with (stage_root / "logs" / "stage.log").open("a", encoding="utf-8") as handle:
                handle.write(line + "\n")

        log(f"STEP 1/5 Input admission run_id={run_id} output={stage_root}")
        # Use the actual DataFrame row count at read time, rather than scanning the TSV twice.
        admission = admit_s3_inputs(
            PROJECT_ROOT, s2_root, inputs["s2_sequence_context"], recount_rows=False
        )
        log(
            f"INPUT S2 run_id={admission['run_id']} path={inputs['s2_sequence_context']} "
            f"expected_rows={admission['sequence_context_row_count']}"
        )
        contexts = read_tsv(inputs["s2_sequence_context"], usecols=_tables.S3_INPUT_COLUMNS)
        if len(contexts) != admission["sequence_context_row_count"]:
            raise ValueError("S2 context row count differs from its manifest")
        log(
            f"STEP 2/5 Generate peptides contexts={len(contexts)} "
            f"events={contexts.event_id.nunique()} lengths={_tables.MHC_CLASS_LENGTHS}"
        )
        tables = build_s3_peptide_tables(contexts, progress=log)
        occurrences = tables["peptide_occurrence"]
        hla_ii = occurrences.loc[occurrences["mhc_class"].eq("HLA_II")].copy()
        log(
            f"STEP 3/5 QC unique_peptides={len(tables['peptide_master'])} "
            f"occurrences_by_class={occurrences.mhc_class.value_counts().to_dict()} "
            f"exclusion_reasons={tables['peptide_exclusion_audit'].qc_reason.value_counts().to_dict()}"
        )
        for check in tables["qc"].itertuples(index=False):
            log(f"QC check={check.check_id} status={check.status} observed={check.observed_value}")

        registry = ContractRegistry(PROJECT_ROOT)
        log(
            "STEP 4/5 Validate formal keys and write tables; HLA-II is a subset of validated occurrences"
        )
        for contract_id, table, output_id in (
            ("peptide_master", tables["peptide_master"], "peptide_master"),
            (
                "splicing_peptide_occurrence",
                occurrences,
                "peptide_occurrence",
            ),
            (
                "splicing_peptide_exclusion_audit",
                tables["peptide_exclusion_audit"],
                "peptide_exclusion_audit",
            ),
            ("s3_qc", tables["qc"], "s3_qc"),
            (
                "splicing_hla_ii_peptide_interface",
                hla_ii,
                "hla_ii_peptide_interface",
            ),
        ):
            registry.validate_declared_columns(list(table.columns), label=contract_id)
            # HLA-II has the identical occurrence key and is only a row subset.
            if output_id != "hla_ii_peptide_interface":
                registry.validate_frame(contract_id, table)
            write_tsv_atomic(table, outputs[output_id])
            log(
                f"OUTPUT path={outputs[output_id]} rows={len(table)} bytes={outputs[output_id].stat().st_size}"
            )

        admitted_contexts = set(occurrences["reconstruction_id"].astype(str))
        n_context_pass = int(
            contexts["reconstruction_id"].astype(str).isin(admitted_contexts).sum()
        )
        n_fail = len(contexts) - n_context_pass
        output_row_counts = {
            "peptide_master": len(tables["peptide_master"]),
            "peptide_occurrence": len(occurrences),
            "peptide_exclusion_audit": len(tables["peptide_exclusion_audit"]),
            "s3_qc": len(tables["qc"]),
            "hla_ii_peptide_interface": len(hla_ii),
        }
        log(
            f"STEP 5/5 Record evidence contexts_with_peptides={n_context_pass} "
            f"contexts_without_peptides={n_fail}"
        )
        write_stage_evidence(
            project_root=PROJECT_ROOT,
            stage_root=stage_root,
            run_id=run_id,
            stage_id=STAGE_ID,
            started_at_epoch=started,
            input_paths=inputs,
            output_paths=outputs,
            output_row_counts=output_row_counts,
            input_row_counts={"s2_sequence_context": len(contexts)},
            counts_by_source={
                "Splicing": {
                    "n_input": len(contexts),
                    "n_pass": n_context_pass,
                    "n_fail": n_fail,
                    "n_unique_events": occurrences["event_id"].nunique(),
                    "n_unique_contexts": occurrences["reconstruction_id"].nunique(),
                    "n_unique_peptides": occurrences["peptide_sequence"].nunique(),
                }
            },
            count_flow=[
                {
                    "run_id": run_id,
                    "source_id": "Splicing",
                    "stage_id": STAGE_ID,
                    "step_order": 1,
                    "step_id": "sequence_context_rows",
                    "record_count": len(contexts),
                },
                {
                    "run_id": run_id,
                    "source_id": "Splicing",
                    "stage_id": STAGE_ID,
                    "step_order": 2,
                    "step_id": "peptide_occurrence_rows",
                    "record_count": len(occurrences),
                },
                {
                    "run_id": run_id,
                    "source_id": "Splicing",
                    "stage_id": STAGE_ID,
                    "step_order": 3,
                    "step_id": "explicit_class_specific_exclusions",
                    "record_count": len(tables["peptide_exclusion_audit"]),
                },
                {
                    "run_id": run_id,
                    "source_id": "Splicing",
                    "stage_id": STAGE_ID,
                    "step_order": 4,
                    "step_id": "unique_peptides",
                    "record_count": len(tables["peptide_master"]),
                },
            ],
            warnings=[
                {
                    "run_id": run_id,
                    "source_id": "Splicing",
                    "stage_id": STAGE_ID,
                    "step_id": "hla_ii_interface",
                    "warning_code": "hla_ii_prediction_not_in_s5",
                    "warning_message": "HLA-II peptide generation is retained as an interface; formal S5 currently predicts HLA-I only",
                }
            ],
        )
        if tables["qc"]["status"].eq("fail").any():
            raise RuntimeError("Splicing S3 blocking QC failed")
        state.complete(
            {
                "blocking_qc_status": "pass",
                "output_manifest_sha256": "not_computed",
                "s2_run_id": admission["run_id"],
                "s2_sequence_context_path": str(inputs["s2_sequence_context"].resolve()),
                "s2_translation_start_method": admission.get(
                    "translation_start_method", "not_recorded"
                ),
                "mapped_transcript_peptide_rule": "at_least_one_generated_HLA_I_8_11mer_crosses_physical_junction",
                "mapped_transcript_gate_scope": "event_reconstruction_all_topologies_before_S4_reference_filter",
            }
        )
        log(f"COMPLETE run_id={run_id} elapsed_seconds={time.time() - started:.2f}")

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
