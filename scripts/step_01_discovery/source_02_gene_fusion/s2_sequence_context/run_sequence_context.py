#!/usr/bin/env python3
# Biological logic | Gene fusions | S2 Sequence reconstruction
# Recover the translated junction for each selected caller transcript pair using the matching
# event payload and reference models.
# Require agreement between the coding sequence, translated peptide and junction coordinates
# before publishing contexts for peptide generation.

"""Run Fusion S2 caller-supported translated junction reconstruction."""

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
STAGE_ID = "S2"
S0_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/00_event_frequency")
S1_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/01_event_transcript")
OUTPUT_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/02_sequence_context")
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
        raise ImportError(f"Loaded unexpected Fusion S2 module for {filename}")
    return module


INPUT_DATA = _load_local("01_input_data.py", "s2_sequence_context.01_input_data")
TRANSCRIPTS = _load_local("02_transcript_models.py", "s2_sequence_context.02_transcript_models")
RECONSTRUCTION = _load_local(
    "03_junction_reconstruction.py", "s2_sequence_context.03_junction_reconstruction"
)
ANALYSIS = _load_local("04_context_analysis.py", "s2_sequence_context.04_context_analysis")
STAGE_OUTPUT = _load_local("05_stage_output.py", "s2_sequence_context.05_stage_output")

CONTEXT_KEY_COLUMNS = ANALYSIS.CONTEXT_KEY_COLUMNS
CONTEXT_COLUMNS = ANALYSIS.CONTEXT_COLUMNS
EXCLUSION_COLUMNS = ANALYSIS.EXCLUSION_COLUMNS
QC_COLUMNS = ANALYSIS.QC_COLUMNS
SOURCE_MAP_COLUMNS = ANALYSIS.SOURCE_MAP_COLUMNS
CONTEXT_TYPE = ANALYSIS.CONTEXT_TYPE
PROJECTION_MODEL = ANALYSIS.PROJECTION_MODEL

# Compatibility exports used by formal biological-boundary tests.
read_tsv = INPUT_DATA.read_tsv
source_payloads = INPUT_DATA.load_source_payloads
load_transcript_models = TRANSCRIPTS.load_transcript_models
versionless_transcript = TRANSCRIPTS.versionless_transcript
transcript_evidence = TRANSCRIPTS.transcript_evidence
classify_orf_stratum = TRANSCRIPTS.classify_orf_stratum
reconstruct_caller_context = RECONSTRUCTION.reconstruct_caller_context
validate_reconstruction = RECONSTRUCTION.validate_reconstruction
source_record_partition_counts = ANALYSIS.source_record_partition_counts
build_tables = ANALYSIS.build_tables
write_tsv_atomic = STAGE_OUTPUT.write_tsv_atomic


def input_paths() -> tuple[
    dict[str, Path],
    dict[tuple[str, str], dict[str, str]],
    dict[tuple[str, str, str], dict[str, str]],
]:
    """Resolve the unchanged S2 input artifact set."""
    s0_root = PROJECT_ROOT / S0_ROOT_REL
    s1_root = PROJECT_ROOT / S1_ROOT_REL
    import importlib

    cohort = importlib.import_module(
        "scripts.step_01_discovery.source_02_gene_fusion.s0_event_frequency.cohort_inputs"
    )
    event_lookup, junction_lookup, external_inputs = INPUT_DATA.load_source_payloads(
        cohort.cohort_inputs()
    )
    inputs = {
        "s0_event_carrier_map": s0_root / "05_event_carrier_map.tsv",
        "s1_event_transcript_master": s1_root / "01_event_transcript_master.tsv",
        "s1_done": s1_root / ".done",
        "gencode_gtf": INPUT_DATA.resolve_gencode_gtf(),
        **external_inputs,
    }
    return inputs, event_lookup, junction_lookup


def output_paths() -> dict[str, Path]:
    """Return the unchanged four-table S2 output contract."""
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    return {
        "sequence_context_master": stage_root / "01_sequence_context_master.tsv",
        "sequence_exclusion_audit": stage_root / "02_sequence_exclusion_audit.tsv",
        "s2_qc": stage_root / "03_qc.tsv",
        "context_source_map": stage_root / "04_context_source_map.tsv",
    }


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + (f"_fusion_{os.getpid()}")
    s1_root = PROJECT_ROOT / S1_ROOT_REL
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    inputs, event_lookup, junction_lookup = input_paths()
    outputs = output_paths()

    state = STAGE_OUTPUT.start_stage(stage_root, run_id)
    try:
        INPUT_DATA.validate_s1_completion(
            s1_root,
            PROJECT_ROOT,
            {"event_transcript_master": inputs["s1_event_transcript_master"]},
        )
        carriers = read_tsv(inputs["s0_event_carrier_map"])
        pairs = read_tsv(inputs["s1_event_transcript_master"])
        transcript_ids = {
            row[field]
            for row in pairs
            for field in ("transcript_id_5prime", "transcript_id_3prime")
            if str(row[field]).startswith("ENST")
        }
        models = load_transcript_models(inputs["gencode_gtf"], transcript_ids)
        contexts, exclusions, qc, source_map = build_tables(
            carriers,
            pairs,
            event_lookup,
            junction_lookup,
            models,
        )
        partition = source_record_partition_counts(carriers, source_map, exclusions)
        tables = {
            "sequence_context_master": contexts,
            "sequence_exclusion_audit": exclusions,
            "s2_qc": qc,
            "context_source_map": source_map,
        }
        columns = {
            "sequence_context_master": CONTEXT_COLUMNS,
            "sequence_exclusion_audit": EXCLUSION_COLUMNS,
            "s2_qc": QC_COLUMNS,
            "context_source_map": SOURCE_MAP_COLUMNS,
        }
        STAGE_OUTPUT.validate_output_contracts(PROJECT_ROOT, tables, columns)
        for artifact_id in (
            "sequence_context_master",
            "sequence_exclusion_audit",
            "s2_qc",
            "context_source_map",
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
                "n_input": partition["n_input"],
                "n_pass": partition["n_pass"],
                "n_fail": partition["n_fail"],
                "n_not_admitted_by_s1": partition["n_not_admitted_by_s1"],
                "n_output_contexts": len(contexts),
                "n_context_source_relations": len(source_map),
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
                    (1, "s0_source_record_relations", len(carriers)),
                    (2, "s1_admitted_source_records", partition["n_input"]),
                    (
                        3,
                        "s1_not_admitted_source_records",
                        partition["n_not_admitted_by_s1"],
                    ),
                    (4, "passed_context_source_relations", partition["n_pass"]),
                    (5, "failed_context_source_relations", partition["n_fail"]),
                    (6, "formal_sequence_context_master_rows", len(contexts)),
                    (7, "unique_paired_transcript_master_rows", len(pairs)),
                )
            ],
        )
        if any(row["status"] == "fail" for row in qc):
            raise RuntimeError("Fusion S2 blocking QC failed")
        STAGE_OUTPUT.complete_stage(state)
    except BaseException as error:
        STAGE_OUTPUT.fail_stage(state, error)
        raise
    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
