#!/usr/bin/env python3
# Biological logic | Neojunctions | S1 Event and transcript interpretation
# Read retained S0 junctions and the tumor reference transcript scope.
# Select compatible models, project the altered junction and publish both successful and failed
# transcript interpretations.
# The expression criterion used here informs model selection and does not establish translation.

"""Splicing S1: load S0 -> select transcripts -> project sequences -> QC -> export.

The analysis unit is one retained gene-junction event x compatible transcript.
GRCh38 / GENCODE v49 introns use 1-based inclusive coordinates. Transcript
selection follows SSNIP Step 11 expression/boundary tiers, then a span check.
Exonic and intronic coordinate projections retain distinct evidence. S0
carrier counts pass through unchanged; S2/S3 translation rules do not change.
"""

from __future__ import annotations

from pathlib import Path
import json
import os
import sys
import time
from datetime import datetime, timezone
from importlib import import_module
from functools import partial
import pandas as pd


# ======================== PARAMETERS ========================
STAGE_ID = "S1"
SOURCE_ID = "Splicing"
OUTPUT_ROOT_REL = Path("02_publication_mainline/03_splicing/02_output/01_event_transcript")
WORK_ROOT_REL = Path("tmp/work/splicing_formal_s1")
REFERENCE_ID = "grch38_primary_assembly_fasta"
DEFAULT_CORES = 20
MIN_CORES = 1
MAX_CORES = 40
PROGRESS_INTERVAL_SECONDS = 30
# Recount only the S0 tables consumed by S1. All S0 artifact sizes are checked.
S0_CONSUMED_TABLES = {"retained_lineage_master", "gene_transcript_index"}
SOURCE_TRANSCRIPTS_REL = Path(
    "data/processed/03_splicing/s0/tumor_reference_scope/03_expressed_reference_transcripts.tsv"
)
METHOD_VERSION = "ssnip11_tiered_transcripts_coordinate_projection_gencode49"
# ============================================================


SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

LOCAL_MODULE_NAMES = (
    "01_io",
    "02_projection",
    "03_projection_data",
    "04_parallel",
    "05_projection_compute",
    "06_tables",
    "07_contracts",
    "08_runtime",
)
for module_name in LOCAL_MODULE_NAMES:
    loaded = sys.modules.get(module_name)
    loaded_file = getattr(loaded, "__file__", None)
    if loaded_file and Path(loaded_file).resolve().parent != SCRIPT_DIR:
        # Numbered helpers in adjacent stages share basenames.  A runner loaded
        # in a long-lived test process must bind its own directory explicitly.
        sys.modules.pop(module_name)

io = import_module("01_io")
compute = import_module("05_projection_compute")
tables_module = import_module("06_tables")
contracts_module = import_module("07_contracts")
runtime = import_module("08_runtime")

ContractRegistry = contracts_module.ContractRegistry
StageRunState = runtime.StageRunState
resolve_s0_root = io.resolve_s0_root


def _resolve_cores() -> int:
    """Resolve the bounded process count used by the expensive projection step."""
    cores = int(os.environ.get("SPLICING_CORES", str(DEFAULT_CORES)))
    if not MIN_CORES <= cores <= MAX_CORES:
        raise ValueError(f"SPLICING_CORES must be within {MIN_CORES}-{MAX_CORES}")
    return cores


def _validate_and_write(
    registry: ContractRegistry,
    contract_id: str,
    table: pd.DataFrame,
    output_path: Path,
) -> None:
    """Validate one formal key contract and atomically publish its TSV."""
    registry.validate_declared_columns(list(table.columns), label=contract_id)
    contract = registry.artifact(contract_id)
    requirements = registry.key_requirements(contract.primary_key_id)
    key_fields = [field for field, _required in requirements]
    missing = sorted(set(key_fields) - set(table.columns))
    if missing:
        raise ValueError(f"Formal key schema failure for {contract_id}: missing={missing}")
    keys = table.loc[:, key_fields].astype(str)
    required_fields = [field for field, required in requirements if required == "true"]
    if required_fields and keys.loc[:, required_fields].apply(
        lambda column: column.str.strip().eq("")
    ).any(axis=None):
        raise ValueError(f"Blank formal key at {contract_id}")
    if keys.duplicated().any():
        raise ValueError(f"Duplicate formal key at {contract_id}")
    io.write_tsv_atomic(table, output_path)


def main() -> int:
    """Run S1 end to end with only files in this directory as Python code."""
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_splicing_{os.getpid()}"
    project_root = SCRIPT_DIR.parents[3]
    s0_root = io.resolve_s0_root(project_root)
    stage_root = project_root / OUTPUT_ROOT_REL
    work_root = project_root / WORK_ROOT_REL / run_id
    inputs = {
        "s0_retained_lineages": s0_root / "05_retained_lineage_master.tsv",
        "s0_gene_transcript_index": s0_root / "06_gene_transcript_index.tsv",
        "s0_done": s0_root / ".done",
    }
    outputs = {
        "event_transcript_master": stage_root / "01_event_transcript_master.tsv",
        "transcript_selection_audit": stage_root / "02_transcript_selection_audit.tsv",
        "projection_master": stage_root / "03_projection_master.tsv",
        "s1_qc": stage_root / "04_qc.tsv",
        "segment_provenance": stage_root / "05_segment_provenance.tsv",
    }

    with StageRunState(stage_root, run_id, STAGE_ID) as state:
        log = partial(io.log_progress, log_path=stage_root / "logs" / "stage.log")

        # 1. Check the completed S0 input and the registered sequence reference.
        log("STEP 1/6 Check inputs and parameters")
        cores = _resolve_cores()
        from scripts.step_01_discovery.shared import junctions

        references = junctions.reference_files()
        genome_fasta = io.registered_path(
            references, "reference_id", REFERENCE_ID, "SPLICING_GENOME_FASTA"
        )
        inputs["genome_fasta"] = genome_fasta
        log(
            f"PARAMETERS cores={cores} progress_interval_seconds={PROGRESS_INTERVAL_SECONDS} "
            f"reference=GRCh38/GENCODE_v49 genome_fasta={genome_fasta} work={work_root}"
        )
        s0_done = runtime.require_done(
            s0_root,
            project_root=project_root,
            row_count_artifacts=S0_CONSUMED_TABLES,
            progress=log,
        )
        log(
            f"INPUT S0 run_id={s0_done.get('run_id', '')} "
            f"method={s0_done.get('method_version', 'not_recorded')}"
        )

        # 2. Read event membership and the protein-coding transcript feature table.
        log(f"STEP 2/6 Read events path={inputs['s0_retained_lineages']}")
        retained = io.read_tsv(inputs["s0_retained_lineages"])
        admitted = retained.loc[retained["retained_for_s3"].map(compute._truthy)]
        log(
            f"FILTER retained_for_s3 input_events={len(retained)} admitted_events={len(admitted)} "
            f"excluded_events={len(retained) - len(admitted)}"
        )
        log(f"READ transcript_features path={inputs['s0_gene_transcript_index']}")
        features = io.read_tsv(inputs["s0_gene_transcript_index"])
        log(f"INPUT feature_rows={len(features)} transcripts={features['transcript_id'].nunique()}")
        source_path = Path(
            os.environ.get(
                "SPLICING_S1_SOURCE_TRANSCRIPTS", str(project_root / SOURCE_TRANSCRIPTS_REL)
            )
        )
        source_transcripts = io.read_tsv(source_path)
        if source_transcripts["transcript_id"].duplicated().any():
            raise ValueError("SSNIP source transcript IDs must be unique")
        source_ids = set(source_transcripts["transcript_id"])
        if not source_ids <= set(features["transcript_id"]):
            raise ValueError("SSNIP source transcript is absent from the S0 feature index")
        features["ssnip_source_transcript"] = features["transcript_id"].isin(source_ids)
        inputs["ssnip_source_transcripts"] = source_path
        log(
            f"INPUT source_transcripts path={source_path} rows={len(source_transcripts)} "
            "definition=any_of_9_tumor_studies_median_TPM>=10"
        )

        # 3. Enumerate all structurally compatible transcript models per event.
        log(
            "STEP 3/6 SSNIP transcript selection: source AND boundary -> source OR boundary "
            "-> gene protein-coding models; then strict span filter"
        )
        routing_audit = []
        tasks = compute.build_reconstruction_tasks(retained, features, routing_audit=routing_audit)
        routing_path = stage_root / "logs" / "06_transcript_routing.tsv"
        routing = pd.DataFrame(
            routing_audit,
            columns=[
                "neo_sj_gene_lineage_id",
                "transcript_id",
                "source_expressed_and_spanning",
                "shared_boundary",
                "spans_junction",
                "transcript_selection",
                "selected",
                "selection_reason",
            ],
        )
        io.write_tsv_atomic(routing, routing_path)
        log(
            f"OUTPUT transcript_routing path={routing_path} rows={len(routing)} "
            f"bytes={routing_path.stat().st_size}"
        )
        for tier, count in (
            tasks.groupby("transcript_selection")["neo_sj_gene_lineage_id"].nunique().items()
        ):
            log(f"SELECTION tier={tier} events={count}")
        n_transcript_tasks = int(tasks["task_scope"].eq("event_transcript").sum())
        log(
            f"TASKS total={len(tasks)} event_transcript={n_transcript_tasks} "
            f"events_without_compatible_transcript={len(tasks) - n_transcript_tasks}"
        )

        # 4. Reconstruct WT/MUT transcript hypotheses; each worker owns its FASTA.
        log("STEP 4/6 Project transcript sequences")
        projection = compute.run_projection_bundle_disk_streaming(
            retained,
            features,
            genome_fasta,
            work_root,
            cores,
            tasks=tasks,
            progress=log,
            progress_interval_seconds=PROGRESS_INTERVAL_SECONDS,
        )
        # 5. Preserve source-event frequencies and audit every failed projection.
        log("STEP 5/6 Build event-transcript tables and biological QC")
        tables = tables_module.build_s1_projection_tables(projection, retained)
        log(
            f"RESULT projections={len(tables['projection_master'])} "
            f"events={tables['event_transcript_master']['event_id'].nunique()} "
            f"exclusions={len(tables['transcript_selection_audit'])}"
        )
        for reason, count in (
            tables["transcript_selection_audit"]["qc_reason"].value_counts().items()
        ):
            log(f"EXCLUSION reason={reason} rows={count}")
        for row in tables["qc"].itertuples(index=False):
            log(
                f"QC check={row.check_id} status={row.status} observed={row.observed_value} "
                f"detail={row.detail}"
            )
        if tables["qc"]["status"].eq("fail").any():
            io.write_tsv_atomic(tables["qc"], outputs["s1_qc"])
            log(f"OUTPUT failed_qc path={outputs['s1_qc']} rows={len(tables['qc'])}")
            raise RuntimeError("Splicing S1 blocking QC failed")

        # 6. Overwrite the stable analysis tables, then record provenance and completion.
        log("STEP 6/6 Validate keys and export analysis tables")
        registry = ContractRegistry(project_root)
        contracts = (
            ("splicing_event_transcript_master", "event_transcript_master"),
            ("splicing_transcript_selection_audit", "transcript_selection_audit"),
            ("splicing_projection_master", "projection_master"),
            ("splicing_segment_provenance", "segment_provenance"),
            ("s1_qc", "qc"),
        )
        for contract_id, table_id in contracts:
            output_id = "s1_qc" if table_id == "qc" else table_id
            _validate_and_write(
                registry,
                contract_id,
                tables[table_id],
                outputs[output_id],
            )
            log(
                f"OUTPUT path={outputs[output_id]} rows={len(tables[table_id])} "
                f"bytes={outputs[output_id].stat().st_size}"
            )

        n_projection = len(tables["projection_master"])
        n_exclusion = len(tables["transcript_selection_audit"])
        runtime.write_stage_evidence(
            project_root=project_root,
            stage_root=stage_root,
            run_id=run_id,
            stage_id=STAGE_ID,
            started_at_epoch=started,
            input_paths=inputs,
            output_paths=outputs,
            output_row_counts={
                "event_transcript_master": len(tables["event_transcript_master"]),
                "transcript_selection_audit": n_exclusion,
                "projection_master": n_projection,
                "s1_qc": len(tables["qc"]),
                "segment_provenance": len(tables["segment_provenance"]),
            },
            counts_by_source={
                SOURCE_ID: {
                    "n_input": n_projection + n_exclusion,
                    "n_pass": n_projection,
                    "n_fail": n_exclusion,
                    "n_unique_events": tables["event_transcript_master"]["event_id"].nunique(),
                    "n_unique_contexts": n_projection,
                    "n_unique_peptides": 0,
                }
            },
            count_flow=[
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 1,
                    "step_id": "sealed_s0_lineages",
                    "record_count": len(retained),
                },
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 2,
                    "step_id": "event_transcript_projection_tasks",
                    "record_count": n_projection + n_exclusion,
                },
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 3,
                    "step_id": "admitted_reconstructions",
                    "record_count": n_projection,
                },
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 4,
                    "step_id": "explicit_projection_exclusions",
                    "record_count": n_exclusion,
                },
            ],
            warnings=[
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_id": "reference_projection",
                    "warning_code": "projection_model_evidence_boundary",
                    "warning_message": (
                        "reference projection is computational reconstruction rather "
                        "than full-length observed transcript evidence"
                    ),
                }
            ],
        )
        state.complete(
            {
                "blocking_qc_status": "pass",
                "resolved_s0_root": str(s0_root),
                "s0_done_sha256": "not_computed",
                "s0_gene_transcript_index_path": str(inputs["s0_gene_transcript_index"].resolve()),
                "s0_gene_transcript_index_sha256": "not_computed",
                "input_manifest_sha256": "not_computed",
                "output_manifest_sha256": "not_computed",
                "projection_cores": cores,
                "method_version": METHOD_VERSION,
                "ssnip_source_transcripts_path": str(source_path.resolve()),
                "s0_run_id": s0_done.get("run_id", ""),
                "s0_method_version": s0_done.get("method_version", "not_recorded"),
            }
        )

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
