#!/usr/bin/env python3
# Biological logic | Annotated splice junctions | S2 Sequence reconstruction
# Reconstruct the native CDS for each exact annotated carrier, then check translation and the
# coding position of the junction.
# Preserve carrier-specific evidence even if other transcripts of the same gene fail.
# Only reversible, coding contexts can supply candidate peptides.

"""Annotated_SJ S2: reconstruct and reverse-validate transcript sequence contexts."""

from __future__ import annotations

from pathlib import Path
import json
import os
import sys
import time
from datetime import datetime, timezone
from importlib import import_module


# ======================== PARAMETERS ========================
STAGE_ID = "S2"
SOURCE_ID = "Annotated_SJ"
S1_ROOT_REL = Path("02_publication_mainline/03c_annotated_SJ/02_output/01_event_transcript")
OUTPUT_ROOT_REL = Path("02_publication_mainline/03c_annotated_SJ/02_output/02_sequence_context")
REFERENCE_ID = "gencode_v49_protein_coding_translation"
REFERENCE_ENV = "ANNOTATED_SJ_GENCODE_TRANSLATION"
# ============================================================


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[3]
while str(SCRIPT_DIR) in sys.path:
    sys.path.remove(str(SCRIPT_DIR))
sys.path.insert(0, str(SCRIPT_DIR))

# Numbered modules intentionally repeat across stages. Evict a same-named module
# loaded from another stage when tests execute multiple runners in one process.
LOCAL_MODULE_NAMES = (
    "01_io",
    "02_transcript_orf",
    "03_context_reconstruction",
    "04_tables",
    "05_contracts",
    "06_runtime",
)
for module_name in LOCAL_MODULE_NAMES:
    loaded = sys.modules.get(module_name)
    loaded_path = Path(getattr(loaded, "__file__", "")).resolve() if loaded else None
    if loaded_path is not None and loaded_path.parent != SCRIPT_DIR:
        sys.modules.pop(module_name, None)

_io = import_module("01_io")
_tables = import_module("04_tables")
_contracts = import_module("05_contracts")
_runtime = import_module("06_runtime")

ContractRegistry = _contracts.ContractRegistry
StageRunState = _runtime.StageRunState
build_s2_context_tables = _tables.build_s2_context_tables
load_reference_proteins = _io.load_reference_proteins
read_tsv = _io.read_tsv
registered_path = _io.registered_path
resolve_s0_root = _io.resolve_s0_root
require_done = _runtime.require_done
validate_manifest_artifact = _runtime.validate_manifest_artifact
write_stage_evidence = _runtime.write_stage_evidence
write_tsv_atomic = _io.write_tsv_atomic


def admit_s2_inputs(
    project_root: Path,
    s0_root: Path,
    s1_root: Path,
    s0_gene_transcript_index: Path,
    s1_projection_master: Path | None = None,
    s1_segment_provenance: Path | None = None,
) -> dict[str, str]:
    """Require sealed S0/S1 identity and a closed non-hash lineage for S2."""
    root = Path(project_root).resolve()
    resolved_s0 = Path(s0_root).resolve()
    resolved_s1 = Path(s1_root).resolve()
    index = Path(s0_gene_transcript_index).resolve()
    projection = (
        Path(s1_projection_master).resolve()
        if s1_projection_master is not None
        else resolved_s1 / "03_projection_master.tsv"
    )
    segments = (
        Path(s1_segment_provenance).resolve()
        if s1_segment_provenance is not None
        else resolved_s1 / "05_segment_provenance.tsv"
    )
    measured_rows = {}
    s0_done = require_done(resolved_s0, project_root=root, measured_rows=measured_rows)
    s1_done = require_done(resolved_s1, project_root=root, measured_rows=measured_rows)
    if str(s1_done.get("stage_id", "")) != "S1":
        raise ValueError("S1 completion seal has the wrong stage identity")
    required_s1_seal = {
        "resolved_s0_root",
        "s0_done_sha256",
        "s0_gene_transcript_index_path",
        "s0_gene_transcript_index_sha256",
        "input_manifest_sha256",
        "output_manifest_sha256",
    }
    missing = sorted(required_s1_seal - set(s1_done))
    if missing:
        raise ValueError(f"S1 completion seal lacks S0 input lineage fields: {missing}")
    for field in (
        "s0_done_sha256",
        "s0_gene_transcript_index_sha256",
        "input_manifest_sha256",
        "output_manifest_sha256",
    ):
        if str(s1_done[field]) != "not_computed":
            raise ValueError(f"S1 completion seal must disable artifact hashing: {field}")
    if Path(str(s1_done["resolved_s0_root"])).resolve() != resolved_s0:
        raise ValueError("S1 input lineage resolved S0 root differs from S2 resolver")
    if Path(str(s1_done["s0_gene_transcript_index_path"])).resolve() != index:
        raise ValueError("S1 input lineage gene-transcript index path differs from S2 input")

    s1_input_manifest = resolved_s1 / "logs" / "04_input_manifest.tsv"
    s1_output_manifest = resolved_s1 / "logs" / "05_output_manifest.tsv"
    validate_manifest_artifact(
        project_root=root,
        manifest_path=s1_input_manifest,
        artifact_id="s0_gene_transcript_index",
        expected_path=index,
        source_id=SOURCE_ID,
        stage_id="S1",
        require_hash_disabled=True,
        measured_rows=measured_rows,
    )
    validate_manifest_artifact(
        project_root=root,
        manifest_path=s1_output_manifest,
        artifact_id="projection_master",
        expected_path=projection,
        source_id=SOURCE_ID,
        stage_id="S1",
        require_hash_disabled=True,
        measured_rows=measured_rows,
    )
    validate_manifest_artifact(
        project_root=root,
        manifest_path=s1_output_manifest,
        artifact_id="segment_provenance",
        expected_path=segments,
        source_id=SOURCE_ID,
        stage_id="S1",
        require_hash_disabled=True,
        measured_rows=measured_rows,
    )
    return {
        "s0_run_id": str(s0_done["run_id"]),
        "s1_run_id": str(s1_done["run_id"]),
        "s0_row_count_scope": "gene_transcript_index_only_other_artifacts_size_checked",
        "s0_done_sha256": "not_computed",
        "s1_done_sha256": "not_computed",
        "s1_input_manifest_sha256": "not_computed",
        "s0_gene_transcript_index_path": str(index),
        "s0_gene_transcript_index_sha256": "not_computed",
        "s0_stage_id": str(s0_done.get("stage_id", "S0")),
    }


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_annotated_sj_{os.getpid()}"
    s0_root = resolve_s0_root(PROJECT_ROOT)
    s1_root = PROJECT_ROOT / S1_ROOT_REL
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    from scripts.step_01_discovery.shared import junctions

    references = junctions.reference_files()
    translation_fasta = registered_path(references, "reference_id", REFERENCE_ID, REFERENCE_ENV)
    inputs = {
        "s0_gene_transcript_index": s0_root / "06_gene_transcript_index.tsv",
        "s0_done": s0_root / ".done",
        "s1_projection_master": s1_root / "03_projection_master.tsv",
        "s1_segment_provenance": s1_root / "05_segment_provenance.tsv",
        "s1_done": s1_root / ".done",
        "s1_input_manifest": s1_root / "logs" / "04_input_manifest.tsv",
        "gencode_translation": translation_fasta,
    }
    outputs = {
        "sequence_context_master": stage_root / "01_sequence_context_master.tsv",
        "sequence_exclusion_audit": stage_root / "02_sequence_exclusion_audit.tsv",
        "s2_qc": stage_root / "03_qc.tsv",
        "context_segment_map": stage_root / "04_context_segment_map.tsv",
        "translation_start_audit": stage_root / "05_translation_start_audit.tsv",
        "alternative_start_candidates": stage_root / "06_alternative_start_candidates.tsv",
    }
    with StageRunState(stage_root, run_id, STAGE_ID) as state:
        (stage_root / "logs").mkdir(exist_ok=True)

        def log(message):
            line = f"[{datetime.now(timezone.utc).isoformat()}] S2 {message}"
            print(line, flush=True)
            with (stage_root / "logs" / "stage.log").open("a", encoding="utf-8") as handle:
                handle.write(line + "\n")

        log("START native annotated CDS with GENCODE translation parity; no alternative ORF search")
        log(
            "CHECK S0: recount consumed GTF index only; other artifacts checked by path/size. "
            "CHECK S1: recount all declared output tables."
        )
        admission = admit_s2_inputs(
            PROJECT_ROOT,
            s0_root,
            s1_root,
            inputs["s0_gene_transcript_index"],
            inputs["s1_projection_master"],
            inputs["s1_segment_provenance"],
        )
        log("INPUT reading S1 projections and segment provenance")
        projection = read_tsv(inputs["s1_projection_master"])
        segments = read_tsv(inputs["s1_segment_provenance"])
        log(
            f"INPUT projections={len(projection)} segments={len(segments)}; reading GTF feature index"
        )
        features = read_tsv(inputs["s0_gene_transcript_index"])
        # Record the observed input rows before narrowing the feature index to the selected ENSTs.
        input_counts = {
            "s0_gene_transcript_index": len(features),
            "s1_projection_master": len(projection),
            "s1_segment_provenance": len(segments),
        }
        transcript_ids = set(projection["transcript_id"].astype(str))
        n_reference_features = len(features)
        features = features.loc[features["transcript_id"].astype(str).isin(transcript_ids)].copy()
        log(
            f"FILTER reference_features={n_reference_features} selected_features={len(features)} "
            f"selected_transcripts={len(transcript_ids)}"
        )
        reference_proteins = load_reference_proteins(translation_fasta, transcript_ids)
        log(f"COMPUTE features={len(features)} reference_proteins={len(reference_proteins)}")
        tables = build_s2_context_tables(projection, segments, features, reference_proteins)
        registry = ContractRegistry(PROJECT_ROOT)
        for contract_id, table_id, output_id in (
            (
                "splicing_sequence_context_master",
                "sequence_context_master",
                "sequence_context_master",
            ),
            (
                "splicing_sequence_exclusion_audit",
                "sequence_exclusion_audit",
                "sequence_exclusion_audit",
            ),
            (
                "splicing_context_segment_map",
                "context_segment_map",
                "context_segment_map",
            ),
            ("s2_qc", "qc", "s2_qc"),
            (
                "splicing_translation_start_audit",
                "translation_start_audit",
                "translation_start_audit",
            ),
            (
                "splicing_alternative_start_candidates",
                "alternative_start_candidates",
                "alternative_start_candidates",
            ),
        ):
            table = tables[table_id]
            registry.validate_declared_columns(list(table.columns), label=contract_id)
            registry.validate_rows(contract_id, table.to_dict("records"))
            write_tsv_atomic(table, outputs[output_id])
            log(f"OUTPUT {outputs[output_id]} rows={len(table)}")
        n_pass = len(tables["sequence_context_master"])
        n_fail = len(tables["sequence_exclusion_audit"])
        log(
            f"RESULT accepted={n_pass} excluded={n_fail}; start_models="
            f"{tables['sequence_context_master'].translation_start_model.value_counts().to_dict()}; "
            f"exclusion_reasons={tables['sequence_exclusion_audit'].qc_reason.value_counts().to_dict()}"
        )
        write_stage_evidence(
            project_root=PROJECT_ROOT,
            stage_root=stage_root,
            run_id=run_id,
            stage_id=STAGE_ID,
            started_at_epoch=started,
            input_paths=inputs,
            input_row_counts=input_counts,
            output_paths=outputs,
            counts_by_source={
                SOURCE_ID: {
                    "n_input": n_pass + n_fail,
                    "n_pass": n_pass,
                    "n_fail": n_fail,
                    "n_unique_events": tables["sequence_context_master"]["event_id"].nunique(),
                    "n_unique_contexts": n_pass,
                    "n_unique_peptides": 0,
                }
            },
            count_flow=[
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 1,
                    "step_id": "s1_projection_rows",
                    "record_count": len(projection),
                },
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 2,
                    "step_id": "validated_context_rows",
                    "record_count": n_pass,
                },
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 3,
                    "step_id": "explicit_context_exclusions",
                    "record_count": n_fail,
                },
            ],
            warnings=[],
            output_row_counts={
                "sequence_context_master": n_pass,
                "sequence_exclusion_audit": n_fail,
                "s2_qc": len(tables["qc"]),
                "context_segment_map": len(tables["context_segment_map"]),
                "translation_start_audit": len(tables["translation_start_audit"]),
                "alternative_start_candidates": len(tables["alternative_start_candidates"]),
            },
        )
        if tables["qc"]["status"].eq("fail").any():
            raise RuntimeError("Annotated_SJ S2 blocking QC failed")
        state.complete(
            {
                "blocking_qc_status": "pass",
                "resolved_s0_root": str(s0_root.resolve()),
                **admission,
                "input_manifest_sha256": "not_computed",
                "output_manifest_sha256": "not_computed",
                "translation_start_method": "native_annotated_cds_no_alternative_start",
            }
        )
        log("COMPLETE all blocking QC passed")
    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
