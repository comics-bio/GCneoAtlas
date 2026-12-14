#!/usr/bin/env python3
# Biological logic | Annotated splice junctions | S0 Event frequency
# Start from GTF-annotated junctions supported by exact transcript–gene relationships.
# Exclude the target from its own reference set.
# Require paired tumor-selective support in ≥10% of eligible patients, then apply the
# parent-tissue GTEx gate before enumerating native carrier transcripts.

"""Independent Annotated_SJ S0: sealed paired-junction event-frequency bundle."""

from __future__ import annotations

from pathlib import Path
import json
import os
import sys
import time
from datetime import datetime, timezone
from importlib import import_module
import pandas as pd


# ======================== PARAMETERS ========================
STAGE_ID = "S0"
OUTPUT_ROOT_REL = Path("02_publication_mainline/03c_annotated_SJ/02_output/00_event_frequency")
WORK_ROOT_REL = Path("data/processed/03c_annotated_SJ/s0")
ANNOTATED_SJ_CORES = 16
SOURCE_COUNT_CACHE_ENV = "ANNOTATED_SJ_S0_SOURCE_COUNT_CACHE"
DUCKDB_MEMORY_LIMIT = "48GB"
FINAL_QC_MEMORY_LIMIT = "48GB"
TUMOR_BATCH_LINEAGES = 1000
TUMOR_STREAM_CONTRACTS = {
    "sample_dual_boundary_usage": "splicing_sample_dual_boundary_usage",
    "tumor_matched_normal_carrier": "splicing_tumor_matched_normal_carrier",
    "kwok_comparator": "splicing_kwok_comparator",
}
SHARED_S0_ROOT_ENV = "ANNOTATED_SJ_REUSE_S0_ROOT"
OUTPUT_FILENAMES = {
    "event_frequency_master": "01_event_frequency_master.tsv",
    "event_membership": "02_event_membership.tsv",
    "exclusion_audit": "03_exclusion_audit.tsv",
    "s0_qc": "04_qc.tsv",
    "retained_lineage_master": "05_retained_lineage_master.tsv",
    "gene_transcript_index": "06_gene_transcript_index.tsv",
    "gencode_junction_dictionary": "07_gencode_junction_dictionary.tsv",
    "paired_sample_manifest": "08_paired_sample_manifest.tsv",
    "star_sj_standardized": "09_star_sj_standardized.tsv",
    "boundary_competitor_set": "10_boundary_competitor_set.tsv",
    "sample_dual_boundary_usage": "11_sample_dual_boundary_usage.tsv",
    "tumor_matched_normal_carrier": "12_tumor_matched_normal_carrier.tsv",
    "gtex_sample_positive": "13_gtex_sample_positive.tsv",
    "gtex_tissue_risk": "14_gtex_tissue_risk.tsv",
    "kwok_comparator": "15_kwok_comparator.tsv",
    "gtex_sample_tissue_manifest": "16_gtex_sample_tissue_manifest.tsv",
    "boundary_competitor_admission_audit": ("17_boundary_competitor_admission_audit.tsv"),
}
CHECKPOINT_FILENAMES = {
    "recurrent_frequency": "05_recurrent_frequency.tsv",
    "recurrent_normal_retained": "08_recurrent_normal_retained.tsv",
}
# ============================================================


EVENT_FREQUENCY_ROOT = Path(__file__).resolve().parent
SCRIPT_ROOT = EVENT_FREQUENCY_ROOT.parent
PROJECT_ROOT = SCRIPT_ROOT.parents[2]
if str(EVENT_FREQUENCY_ROOT) not in sys.path:
    sys.path.insert(0, str(EVENT_FREQUENCY_ROOT))

_io = import_module("01_io")
_inputs = import_module("02_inputs")
_source = import_module("03_source")
_event_frequency = import_module("05_event_frequency")
_bundle = import_module("07_bundle")
_contracts = import_module("08_contracts")
_runtime = import_module("09_runtime")
_resume = import_module("10_resume")
_gtexv2 = import_module("11_gtexv2")
_reference_scope = import_module("14_tumor_reference_scope")
_subset_cache = import_module("15_cohort_subset_cache")
METHOD_VERSION = "annotated_sj_exact_carriers_sample_max_ref_self_excluded_normal2_10_psr1pct"

write_tsv_atomic = _io.write_tsv_atomic
ContractRegistry = _contracts.ContractRegistry
StageRunState = _runtime.StageRunState
write_stage_evidence = _runtime.write_stage_evidence
count_tsv_rows = _runtime.count_tsv_rows
registered_path = _inputs.registered_path
MAX_STAR_STANDARDIZATION_WORKERS = _source.MAX_STAR_STANDARDIZATION_WORKERS
validate_and_standardize_paired_manifest = _source.validate_and_standardize_paired_manifest
write_standardized_star_sj = _source.write_standardized_star_sj
RECURRENCE_MIN_RATE = _event_frequency.RECURRENCE_MIN_RATE
TUMOR_MIN_READS = _event_frequency.TUMOR_MIN_READS
compute_duckdb_tumor_stage = _event_frequency.compute_duckdb_tumor_stage
compute_gtex_stage = _gtexv2.compute_gtex_stage
load_tumor_host_gene_tpm = _event_frequency.load_tumor_host_gene_tpm
prepare_duckdb_cohort_tables = _event_frequency.prepare_duckdb_cohort_tables
ambiguous_strand_exclusions = _bundle.ambiguous_strand_exclusions
build_competitor_admission_qc = _bundle.build_competitor_admission_qc
build_formal_s0_tables = _bundle.build_formal_s0_tables
build_s0_gtf_resources = _bundle.build_s0_gtf_resources
extract_duckdb_exclusions = _bundle.extract_duckdb_exclusions
validate_input_manifest_snapshots = _bundle.validate_input_manifest_snapshots
write_input_manifest_snapshot = _bundle.write_input_manifest_snapshot
CHECKPOINT_PHASES = _resume.CHECKPOINT_PHASES
checkpoint_prepared_table_row_counts = _resume.checkpoint_prepared_table_row_counts
checkpoint_row_count = _resume.checkpoint_row_count
load_checkpoint_table = _resume.load_checkpoint_table
load_prepared_duckdb_tables = _resume.load_prepared_duckdb_tables
prepared_table_row_counts = _resume.prepared_table_row_counts
record_resume_attempt = _resume.record_resume_attempt
requested_resume_run_id = _resume.requested_resume_run_id
select_highest_checkpoint = _resume.select_highest_checkpoint
validate_resume_state = _resume.validate_resume_state
write_checkpoint = _resume.write_checkpoint


def _validate_contract_table(
    registry: ContractRegistry,
    contract_id: str,
    table: pd.DataFrame,
) -> None:
    """Validate formal primary keys with vectorized DataFrame operations."""
    registry.validate_table_key_schema(contract_id, list(table.columns), [])
    requirements = registry.key_requirements(registry.artifact(contract_id).primary_key_id)
    key_fields = [field for field, _required in requirements]
    required_fields = [field for field, required in requirements if required == "true"]
    normalized = table.loc[:, key_fields].astype(str)
    for field in key_fields:
        normalized[field] = normalized[field].str.strip()
    if required_fields and normalized.loc[:, required_fields].eq("").any(axis=None):
        raise ValueError(f"Blank formal key in {contract_id}")
    if normalized.duplicated(key_fields).any():
        raise ValueError(f"Duplicate formal key in {contract_id}")


def _report_phase(run_id: str, phase: str, started: float) -> float:
    """Emit one machine-readable phase duration and start the next timer."""
    now = time.perf_counter()
    print(
        json.dumps(
            {
                "run_id": run_id,
                "phase": phase,
                "elapsed_seconds": round(now - started, 3),
            },
            sort_keys=True,
        ),
        flush=True,
    )
    return now


def star_standardization_run_metadata(
    *,
    cores: int,
    paired_sample_count: int,
) -> dict[str, int | str]:
    """Bound STAR workers independently from downstream DuckDB cores."""
    workers = max(
        1,
        min(cores, MAX_STAR_STANDARDIZATION_WORKERS, paired_sample_count),
    )
    return {
        "star_standardization_workers": workers,
        "star_standardization_execution_mode": ("serial" if workers == 1 else "parallel"),
    }


def checkpoint_artifact_paths(
    outputs: dict[str, Path],
    database_path: Path,
    work_root: Path,
) -> dict[str, dict[str, Path]]:
    """Declare the exact fixed artifacts needed to resume each expensive phase."""
    source = {
        output_id: outputs[output_id]
        for output_id in (
            "gene_transcript_index",
            "gencode_junction_dictionary",
            "paired_sample_manifest",
            "star_sj_standardized",
            "gtex_sample_tissue_manifest",
        )
    }
    source.update(
        {
            key: work_root / "tumor_reference_scope" / filename
            for key, filename in _reference_scope.OUTPUT_FILES.items()
        }
    )
    duckdb = {**source, "duckdb_database": database_path}
    tumor = {
        **duckdb,
        "sample_dual_boundary_usage": outputs["sample_dual_boundary_usage"],
        "tumor_matched_normal_carrier": outputs["tumor_matched_normal_carrier"],
        "kwok_comparator": outputs["kwok_comparator"],
        "recurrent_frequency_checkpoint": (work_root / CHECKPOINT_FILENAMES["recurrent_frequency"]),
    }
    gtex = {
        **tumor,
        "gtex_sample_positive": outputs["gtex_sample_positive"],
        "gtex_tissue_risk": outputs["gtex_tissue_risk"],
        "recurrent_normal_retained_checkpoint": (
            work_root / CHECKPOINT_FILENAMES["recurrent_normal_retained"]
        ),
    }
    return {
        "source_standardization": source,
        "duckdb_cohort_tables": duckdb,
        "tumor_pair_frequency": tumor,
        "gtex_normal_tissue": gtex,
    }


def checkpoint_artifacts(
    paths: dict[str, Path],
    row_counts: dict[str, int],
) -> dict[str, tuple[Path, int | None]]:
    """Attach known TSV row counts without rescanning completed outputs."""
    return {artifact_id: (path, row_counts.get(artifact_id)) for artifact_id, path in paths.items()}


def load_source_checkpoint(
    outputs: dict[str, Path],
    payload: dict[str, object],
    discovered_paired: pd.DataFrame,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    dict[str, int],
    dict[str, int | str],
]:
    """Load the persisted source phase and close its registered identities."""
    paired = load_checkpoint_table(
        outputs["paired_sample_manifest"],
        payload,
        "paired_sample_manifest",
        {
            "study",
            "patient_id",
            "sample_id",
            "sample_role",
            "sj_path",
            "rsem_gene_path",
            "cohort_id",
            "manifest_id",
        },
        dtype=str,
    )
    if not paired.equals(discovered_paired):
        raise ValueError("S0 resume paired manifest differs from the registered input")
    feature_index = load_checkpoint_table(
        outputs["gene_transcript_index"],
        payload,
        "gene_transcript_index",
        {"chromosome", "feature", "start", "end", "strand", "gene_id"},
    )
    junction_dictionary = load_checkpoint_table(
        outputs["gencode_junction_dictionary"],
        payload,
        "gencode_junction_dictionary",
        {
            "chromosome",
            "strand",
            "intron_start_1based",
            "intron_end_1based",
            "gene_id",
            "transcript_id",
        },
    )
    gtex_samples = load_checkpoint_table(
        outputs["gtex_sample_tissue_manifest"],
        payload,
        "gtex_sample_tissue_manifest",
        {"sample_id", "parent_tissue"},
    )
    star_header = pd.read_csv(
        outputs["star_sj_standardized"],
        sep="\t",
        nrows=0,
        keep_default_na=False,
    )
    required_star = {
        "source_record_locator",
        "source_file",
        "source_record_line_number",
        "patient_id",
        "sample_id",
        "sample_role",
        "chromosome",
        "intron_start_1based",
        "intron_end_1based",
        "unique_junction_reads",
        "gtf_annotation_status",
    }
    missing_star = sorted(required_star - set(star_header.columns))
    if missing_star:
        raise ValueError(f"S0 resume standardized STAR missing columns: {missing_star}")
    star_summary = {"row_count": checkpoint_row_count(payload, "star_sj_standardized")}
    metadata = payload.get("metadata")
    if not isinstance(metadata, dict):
        raise ValueError("S0 source checkpoint metadata is malformed")
    star_metadata = {
        "star_standardization_workers": metadata.get(
            "star_standardization_workers", "not_recorded"
        ),
        "star_standardization_execution_mode": metadata.get(
            "star_standardization_execution_mode", "not_recorded"
        ),
    }
    return (
        paired,
        feature_index,
        junction_dictionary,
        gtex_samples,
        star_summary,
        star_metadata,
    )


def load_tumor_checkpoint(
    outputs: dict[str, Path],
    work_root: Path,
    payload: dict[str, object],
) -> dict[str, pd.DataFrame]:
    """Load the patient-level usage, carrier and recurrence checkpoint."""
    return {
        "sample_dual_boundary_usage": load_checkpoint_table(
            outputs["sample_dual_boundary_usage"],
            payload,
            "sample_dual_boundary_usage",
            {"patient_id", "sample_id", "neo_sj_gene_lineage_id", "sample_role"},
        ),
        "tumor_matched_normal_carrier": load_checkpoint_table(
            outputs["tumor_matched_normal_carrier"],
            payload,
            "tumor_matched_normal_carrier",
            {
                "patient_id",
                "neo_sj_gene_lineage_id",
                "tumor_carrier",
                "matched_normal_reads",
                "matched_normal_depth",
                "matched_normal_positive",
                "dominant_overlap_junction_id",
                "usage_method",
                "matched_normal_reference_junction_id",
                "reference_candidate_count",
                "tumor_reference_status",
                "matched_normal_reference_status",
                "matched_normal_reference_candidate_count",
            },
        ),
        "recurrent_frequency": load_checkpoint_table(
            work_root / CHECKPOINT_FILENAMES["recurrent_frequency"],
            payload,
            "recurrent_frequency_checkpoint",
            {
                "neo_sj_gene_lineage_id",
                "carrier_patients",
                "eligible_paired_patients",
                "positive_sample_rate",
                "recurrent",
                "observed_sample_count",
            },
        ),
        "kwok_comparator": load_checkpoint_table(
            outputs["kwok_comparator"],
            payload,
            "kwok_comparator",
            {"neo_sj_gene_lineage_id", "patient_id", "tumor_sample_id"},
        ),
    }


def load_gtex_checkpoint(
    outputs: dict[str, Path],
    work_root: Path,
    payload: dict[str, object],
) -> dict[str, pd.DataFrame]:
    """Load the GTEx sample, tissue and retained-lineage checkpoint."""
    return {
        "gtex_sample_positive": load_checkpoint_table(
            outputs["gtex_sample_positive"],
            payload,
            "gtex_sample_positive",
            {
                "neo_sj_gene_lineage_id",
                "sample_id",
                "parent_tissue",
                "dominant_overlap_junction_id",
                "reference_unique_reads",
                "reference_candidate_count",
                "reference_status",
                "usage_method",
            },
        ),
        "gtex_tissue_risk": load_checkpoint_table(
            outputs["gtex_tissue_risk"],
            payload,
            "gtex_tissue_risk",
            {"neo_sj_gene_lineage_id", "parent_tissue"},
        ),
        "recurrent_normal_retained": load_checkpoint_table(
            work_root / CHECKPOINT_FILENAMES["recurrent_normal_retained"],
            payload,
            "recurrent_normal_retained_checkpoint",
            {
                "neo_sj_gene_lineage_id",
                "retained_for_s3",
                "hard_normal_tissue_exclusion",
                "target_organ_background_flag",
                "immune_privileged_expression_flag",
                "any_parent_tissue_not_evaluable",
            },
        ),
    }


def _report_reused_phase(run_id: str, phase: str) -> float:
    """Emit one explicit checkpoint reuse record and reset the phase timer."""
    print(
        json.dumps(
            {
                "run_id": run_id,
                "phase": phase,
                "status": "reused_validated_checkpoint",
            },
            sort_keys=True,
        ),
        flush=True,
    )
    return time.perf_counter()


def _run_s0() -> int:
    """Write stable outputs directly and explicitly reuse independent completed steps."""
    started = time.time()
    _io.current_phase = "input_inventory"
    _io.phase_started = time.monotonic()
    execution_mode = os.environ.get("ANNOTATED_SJ_S0_MODE", "resume").strip()
    if execution_mode not in {"resume", "recompute"}:
        raise ValueError("ANNOTATED_SJ_S0_MODE must be resume or recompute")
    if requested_resume_run_id():
        raise ValueError(
            "Per-run staging resume retired; use ANNOTATED_SJ_S0_MODE=resume on stable outputs"
        )
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_annotated_sj_{os.getpid()}"
    cores = int(os.environ.get("ANNOTATED_SJ_CORES", str(ANNOTATED_SJ_CORES)))
    if not 1 <= cores <= 40:
        raise ValueError("ANNOTATED_SJ_CORES must be within 1-40")
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    _final_stage_root = stage_root
    work_root = PROJECT_ROOT / WORK_ROOT_REL
    work_root.mkdir(parents=True, exist_ok=True)
    stage_root.mkdir(parents=True, exist_ok=True)
    if (stage_root / ".running").exists():
        raise RuntimeError(
            "Existing .running marker blocks concurrent S0 writes; inspect its owner before resuming"
        )
    database_path = work_root / "annotated_sj_s0.duckdb"
    requested_steps = set(
        filter(None, os.environ.get("ANNOTATED_SJ_S0_RECOMPUTE_STEPS", "").split(","))
    )
    known_steps = {
        "sample_manifests",
        "gtf_annotation",
        "tumor_reference_expression",
        "star_standardization",
        "duckdb_cohort_tables",
        "tumor_sample_references",
        "tumor_pair_tables",
        "tumor_pair_frequency",
        "gtex_normal_tissue",
        "star_final_qc",
    }
    if requested_steps - known_steps:
        raise ValueError(f"Unknown recompute steps: {sorted(requested_steps - known_steps)}")
    recompute_steps = known_steps if execution_mode == "recompute" else requested_steps
    reused_steps = []
    resume_phase = "independent_steps"
    resume_attempt_count = 0
    print(
        json.dumps(
            {
                "time": _runtime.utc_now(),
                "action": "RUN_START",
                "run_id": run_id,
                "mode": execution_mode,
                "recompute_steps": sorted(recompute_steps),
                "cores": cores,
                "output_root": str(stage_root),
                "work_root": str(work_root),
                "method_version": METHOD_VERSION,
            }
        ),
        flush=True,
    )

    from scripts.step_01_discovery.shared import junctions

    references = junctions.reference_files()
    sources = junctions.source_files()
    pair_source = registered_path(
        sources,
        "source_id",
        "paired_sample_manifest",
        "ANNOTATED_SJ_PAIR_MANIFEST",
    )
    gtex_manifest = registered_path(
        sources, "source_id", "gtexv2_unique_manifest", "ANNOTATED_SJ_GTEXV2_UNIQUE_MANIFEST"
    )
    gtex_raw_root = registered_path(
        sources,
        "source_id",
        "gtexv2_unique_root",
        "ANNOTATED_SJ_GTEXV2_UNIQUE_ROOT",
        directory=True,
    )
    gtex_metadata = registered_path(
        sources, "source_id", "gtexv2_sample_scope", "ANNOTATED_SJ_GTEXV2_SAMPLE_SCOPE"
    )
    gtex_record_scope = _gtexv2.load_sample_scope(gtex_metadata)
    gtex_raw_paths = _gtexv2.unique_input_paths(gtex_manifest, gtex_raw_root, gtex_record_scope)
    gtf = registered_path(
        references,
        "reference_id",
        "gencode_v49_primary_comprehensive_gtf",
        "ANNOTATED_SJ_GENCODE_GTF",
    )
    policy_path = Path(junctions.__file__)
    outputs = {output_id: stage_root / filename for output_id, filename in OUTPUT_FILENAMES.items()}
    from scripts.step_01_discovery.shared.transcript_expression import require_unique_columns

    require_unique_columns(pair_source)
    discovered_paired = validate_and_standardize_paired_manifest(
        pd.read_csv(pair_source, sep="\t", dtype=str, keep_default_na=False)
    )
    source_cache_path = os.environ.get(SOURCE_COUNT_CACHE_ENV, "").strip()
    source_cache_root = Path(source_cache_path) if source_cache_path else None
    source_cache = None
    if source_cache_root is not None:
        source_cache = _subset_cache.prepare_source_cache(
            source_cache_root,
            stage_root,
            work_root,
            discovered_paired,
            database_name="annotated_sj_s0.duckdb",
            threads=1,
        )
        previous_gtf = source_cache["source_checkpoints"]["star_standardization"]["inputs"][
            "gencode_gtf"
        ]
        if _subset_cache.file_info(gtf) != previous_gtf:
            raise ValueError("Registered GTF differs from the preserved source observations")
    input_paths = {
        "registered_pair_manifest": pair_source,
        "gencode_gtf": gtf,
        "gtexv2_unique_manifest": gtex_manifest,
        "gtexv2_sample_scope": gtex_metadata,
        **gtex_raw_paths,
    }
    if source_cache_root is not None:
        input_paths["source_count_cache_metadata"] = source_cache_root / "source_cache.json"
    for row in discovered_paired.itertuples(index=False):
        input_paths[f"star_sj_{row.sample_id}"] = Path(row.sj_path)
        if row.sample_role == "Tumor":
            input_paths[f"rsem_gene_{row.sample_id}"] = Path(row.rsem_gene_path)
    isoform_manifest = _reference_scope.tumor_isoform_manifest(discovered_paired)
    input_paths.update(
        {
            f"rsem_isoform_{row.sample_id}": Path(row.rsem_isoform_path)
            for row in isoform_manifest.itertuples(index=False)
        }
    )
    pre_input_manifest = stage_root / "logs" / "00_pre_run_input_manifest.tsv"
    star_inputs = {
        key: path
        for key, path in input_paths.items()
        if key.startswith("star_sj_") or key in {"registered_pair_manifest", "gencode_gtf"}
    }
    star_parameters = {"definition": "full_gtf_annotation_unique_counts_v1"}
    shared_source = os.environ.get(SHARED_S0_ROOT_ENV, "").strip()
    shared = None
    gtex_source_inputs = {
        **gtex_raw_paths,
        "gtexv2_sample_scope": gtex_metadata,
        "gtexv2_unique_manifest": gtex_manifest,
    }
    if shared_source:
        expression_source_inputs = {
            key: path
            for key, path in input_paths.items()
            if key.startswith("rsem_isoform_") or key in {"registered_pair_manifest", "gencode_gtf"}
        }
        shared = _resume.admit_shared_s0(
            Path(shared_source), star_inputs, expression_source_inputs, gtex_source_inputs
        )
        shared_star = shared["outputs"]["star_sj_standardized"]
        alias = outputs["star_sj_standardized"]
        if alias.exists() or alias.is_symlink():
            if not alias.is_symlink() or alias.resolve() != shared_star.resolve():
                raise ValueError("Shared STAR alias conflicts with an existing branch file")
        else:
            alias.parent.mkdir(parents=True, exist_ok=True)
            alias.symlink_to(shared_star)
        # All processing reads the original table; no writer receives its path.
        outputs["star_sj_standardized"] = shared_star
        evidence = {
            "source_run_id": shared["source_run_id"],
            "source_root": str(shared["source_root"]),
            "verified_raw_input_count": shared["verified_raw_input_count"],
            "shared_artifacts": _resume.file_metadata(
                {**shared["outputs"], "observed_database": shared["observed_database"]}
            ),
            "gtex_cache": str(shared["gtex_root"]),
            "not_reused": [
                "event_selection",
                "patient_carrier_calls",
                "tissue_positive_calls",
                "candidate_membership",
            ],
        }
        reuse_path = work_root / "shared_s0_reuse.json"
        _io.write_json_atomic(evidence, reuse_path)
        input_paths.update(shared_source_done=shared["source_done"], shared_s0_reuse=reuse_path)
        print(
            json.dumps(
                {
                    "action": "SHARED_S0_ADMITTED",
                    "source_run_id": shared["source_run_id"],
                    "star_bytes": shared_star.stat().st_size,
                    "source_remains_read_only": True,
                }
            ),
            flush=True,
        )
    if shared is None and outputs["star_sj_standardized"].is_symlink():
        raise ValueError(
            "A shared STAR alias requires explicit source reuse; refusing to overwrite it"
        )
    star_outputs = {"star_sj_standardized": outputs["star_sj_standardized"]}
    if shared is None and "star_standardization" not in recompute_steps:
        _resume.adopt_published_star(
            PROJECT_ROOT, stage_root, work_root, run_id, star_inputs, star_parameters, star_outputs
        )
    legacy_gtex_root = (
        shared["gtex_root"]
        if shared is not None
        else _resume.published_gtex_context(PROJECT_ROOT, stage_root, work_root, gtex_source_inputs)
    )
    with StageRunState(stage_root, run_id, STAGE_ID) as state:
        phase_started = time.perf_counter()
        pre_input_count = write_input_manifest_snapshot(
            PROJECT_ROOT, input_paths, pre_input_manifest, run_id
        )
        phase_started = _report_phase(run_id, "input_inventory", phase_started)
        policy = junctions.tissue_policy()
        _gtexv2.validate_tissue_policy(policy, gtex_record_scope)
        paired = discovered_paired
        if paired.cohort_id.nunique() != 1 or paired.manifest_id.nunique() != 1:
            raise ValueError("Strict pair manifest must contain one cohort_id and manifest_id")
        checkpoint_rows = {}
        checkpoint_metadata = {"method_version": METHOD_VERSION}

        phase = "sample_manifests"
        dependencies = {"pairs": pair_source, "gtex_scope": gtex_metadata}
        parameters = {"definition": "registered_pairs_primary_tissues_v1"}
        artifacts = {
            key: outputs[key] for key in ["paired_sample_manifest", "gtex_sample_tissue_manifest"]
        }
        saved = _resume.reusable_step(
            work_root,
            phase,
            dependencies,
            parameters,
            artifacts,
            recompute=phase in recompute_steps,
        )
        if saved:
            gtex_samples = pd.read_csv(
                artifacts["gtex_sample_tissue_manifest"], sep="\t", keep_default_na=False
            )
            reused_steps.append(phase)
        else:
            gtex_samples = _gtexv2.sample_tissue_manifest(gtex_record_scope)
            write_tsv_atomic(paired, artifacts["paired_sample_manifest"])
            write_tsv_atomic(gtex_samples, artifacts["gtex_sample_tissue_manifest"])
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                dependencies,
                parameters,
                artifacts,
                {
                    "paired_sample_manifest": len(paired),
                    "gtex_sample_tissue_manifest": len(gtex_samples),
                },
            )
        checkpoint_rows.update(saved["rows"])

        phase = "gtf_annotation"
        dependencies = {"gtf": gtf}
        parameters = {"definition": "full_junction_truth_all_transcripts_of_PC_genes_nonmt_v1"}
        artifacts = {
            key: outputs[key] for key in ["gene_transcript_index", "gencode_junction_dictionary"]
        }
        saved = _resume.reusable_step(
            work_root,
            phase,
            dependencies,
            parameters,
            artifacts,
            recompute=phase in recompute_steps,
        )
        if saved:
            feature_index = pd.read_csv(
                artifacts["gene_transcript_index"], sep="\t", keep_default_na=False
            )
            junction_dictionary = pd.read_csv(
                artifacts["gencode_junction_dictionary"], sep="\t", keep_default_na=False
            )
            reused_steps.append(phase)
        else:
            feature_index, junction_dictionary, _ = build_s0_gtf_resources(gtf)
            write_tsv_atomic(feature_index, artifacts["gene_transcript_index"])
            write_tsv_atomic(junction_dictionary, artifacts["gencode_junction_dictionary"])
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                dependencies,
                parameters,
                artifacts,
                {
                    "gene_transcript_index": len(feature_index),
                    "gencode_junction_dictionary": len(junction_dictionary),
                },
            )
        checkpoint_rows.update(saved["rows"])

        phase = "tumor_reference_expression"
        dependencies = {
            key: path
            for key, path in input_paths.items()
            if key.startswith("rsem_isoform_") or key in {"registered_pair_manifest", "gencode_gtf"}
        }
        parameters = {
            "definition": "any_study_strict_PC_nonmt_exact_junctions_v1",
            "median_tpm": _reference_scope.MIN_TRANSCRIPT_MEDIAN_TPM,
        }
        artifacts = {
            key: work_root / "tumor_reference_scope" / name
            for key, name in _reference_scope.OUTPUT_FILES.items()
        }
        saved = _resume.reusable_step(
            work_root,
            phase,
            dependencies,
            parameters,
            artifacts,
            recompute=phase in recompute_steps,
        )
        if saved:
            reused_steps.append(phase)
        else:
            if shared is not None:
                strict = feature_index.loc[
                    feature_index.feature.eq("transcript")
                    & feature_index.gene_type.eq("protein_coding")
                    & feature_index.transcript_type.eq("protein_coding")
                    & ~feature_index.chromosome.isin(["chrM", "MT", "M"]),
                    ["transcript_id", "gene_id"],
                ]
                prior = pd.read_csv(
                    shared["outputs"]["transcript_study_medians"],
                    sep="\t",
                    usecols=["transcript_id", "gene_id"],
                )
                if (
                    not strict.sort_values("transcript_id")
                    .reset_index(drop=True)
                    .equals(prior.sort_values("transcript_id").reset_index(drop=True))
                ):
                    raise ValueError(
                        "Shared tumor reference transcript identities differ from the current strict-PC scope"
                    )
                metadata = _resume.copy_shared_outputs(shared, phase, artifacts)
                reused_steps.append("shared_tumor_reference_expression")
            elif source_cache is not None:
                metadata = _subset_cache.rebuild_reference_scope(
                    source_cache,
                    paired,
                    feature_index,
                    junction_dictionary,
                    work_root / "tumor_reference_scope",
                    _reference_scope.OUTPUT_FILES,
                    median_tpm=_reference_scope.MIN_TRANSCRIPT_MEDIAN_TPM,
                )
            else:
                metadata = _reference_scope.build_tumor_reference_scope(
                    paired,
                    feature_index,
                    junction_dictionary,
                    work_root / "tumor_reference_scope",
                    threads=cores,
                )
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                dependencies,
                parameters,
                artifacts,
                metadata["reference_scope_row_counts"],
                metadata,
            )
        checkpoint_metadata.update(saved["metadata"])
        checkpoint_rows.update(saved["rows"])

        phase = "star_standardization"
        saved = _resume.reusable_step(
            work_root,
            phase,
            star_inputs,
            star_parameters,
            star_outputs,
            recompute=phase in recompute_steps,
        )
        if saved:
            star_standardization_metadata = saved["metadata"]
            reused_steps.append(phase)
        elif shared is not None:
            original = shared["checkpoints"][phase]
            star_standardization_metadata = {
                **original["metadata"],
                "shared_source_run_id": shared["source_run_id"],
                "star_standardization_execution_mode": "read_only_shared_completed_source",
            }
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                star_inputs,
                star_parameters,
                star_outputs,
                original["rows"],
                star_standardization_metadata,
            )
            reused_steps.append("shared_star_standardization")
        elif source_cache is not None:
            star_summary = _subset_cache.filter_standardized_star(
                source_cache["artifacts"]["standardized_star"]["path"],
                outputs["star_sj_standardized"],
                paired,
                threads=min(cores, 4),
            )
            expected_source_rows = source_cache["source_checkpoints"]["star_standardization"][
                "rows"
            ]["star_sj_standardized"]
            if star_summary["source_row_count"] != expected_source_rows:
                raise ValueError("Preserved standardized STAR row count changed")
            star_standardization_metadata = {
                "star_standardization_workers": min(cores, 4),
                "star_standardization_execution_mode": "validated_source_rows_subset",
                "source_count_cache_run_id": source_cache["source_run_id"],
                "source_row_count": star_summary["source_row_count"],
                "sample_row_counts": star_summary["sample_row_counts"],
            }
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                star_inputs,
                star_parameters,
                star_outputs,
                {"star_sj_standardized": star_summary["row_count"]},
                star_standardization_metadata,
            )
        else:
            coordinates = junction_dictionary[
                ["chromosome", "strand", "intron_start_1based", "intron_end_1based"]
            ].drop_duplicates()
            annotation_keys = set(coordinates.itertuples(index=False, name=None))
            star_standardization_metadata = star_standardization_run_metadata(
                cores=cores, paired_sample_count=len(paired)
            )
            star_summary, _ = write_standardized_star_sj(
                paired,
                annotation_keys,
                outputs["star_sj_standardized"],
                workers=int(star_standardization_metadata["star_standardization_workers"]),
            )
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                star_inputs,
                star_parameters,
                star_outputs,
                {"star_sj_standardized": int(star_summary["row_count"])},
                star_standardization_metadata,
            )
        star_summary = {"row_count": saved["rows"]["star_sj_standardized"]}
        checkpoint_rows.update(saved["rows"])
        checkpoint_metadata.update(star_standardization_metadata)

        phase = "duckdb_cohort_tables"
        dependencies = {
            key: outputs[key]
            for key in [
                "star_sj_standardized",
                "gene_transcript_index",
                "gencode_junction_dictionary",
            ]
        }
        if shared is not None:
            dependencies["shared_observed_database"] = shared["observed_database"]
        parameters = {
            "definition": "exact_annotated_junction_carrier_gene_mapping_v1",
            "min_tumor_reads": TUMOR_MIN_READS,
        }
        artifacts = {"duckdb_database": database_path}
        saved = _resume.reusable_step(
            work_root,
            phase,
            dependencies,
            parameters,
            artifacts,
            recompute=phase in recompute_steps,
            mutable_outputs=("duckdb_database",),
        )
        if saved:
            prepared = load_prepared_duckdb_tables(
                database_path, saved["metadata"]["prepared_table_row_counts"]
            )
            reused_steps.append(phase)
        else:
            prepared = prepare_duckdb_cohort_tables(
                star_sj_path=outputs["star_sj_standardized"],
                feature_index_path=outputs["gene_transcript_index"],
                junction_dictionary_path=outputs["gencode_junction_dictionary"],
                database_path=database_path,
                memory_limit=DUCKDB_MEMORY_LIMIT,
                threads=cores,
                observed_database=shared["observed_database"] if shared is not None else None,
            )
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                dependencies,
                parameters,
                artifacts,
                {},
                {"prepared_table_row_counts": prepared_table_row_counts(prepared)},
            )
        for table, rows in saved["metadata"]["prepared_table_row_counts"].items():
            print(
                json.dumps(
                    {"phase": phase, "action": "DATABASE_TABLE", "table": table, "rows": rows}
                ),
                flush=True,
            )

        phase = "tumor_pair_frequency"
        dependencies = {
            key: path for key, path in input_paths.items() if key.startswith("rsem_gene_")
        }
        dependencies.update(
            {
                "prepared_checkpoint": _resume.step_marker(work_root, "duckdb_cohort_tables"),
                "pairs": pair_source,
                "reference_junctions": work_root
                / "tumor_reference_scope"
                / _reference_scope.OUTPUT_FILES["tumor_reference_junctions"],
            }
        )
        if source_cache_root is not None:
            dependencies["source_count_cache_metadata"] = source_cache_root / "source_cache.json"
        parameters = {
            "definition": "sample_max_excluding_target_tumor_expression_normal_full_gtf_v1",
            "reads": _event_frequency.TUMOR_MIN_READS,
            "depth": _event_frequency.TUMOR_MIN_DEPTH,
            "usage": _event_frequency.TUMOR_MIN_USAGE,
            "normal_reads": _event_frequency.GTEX_MIN_READS,
            "normal_depth": _event_frequency.GTEX_MIN_DEPTH,
            "normal_usage": _event_frequency.GTEX_MIN_USAGE,
            "rounding": _event_frequency.USAGE_DECIMALS,
            "gene_tpm_exclusive": _event_frequency.TUMOR_MIN_TPM_EXCLUSIVE,
            "recurrence_numerator": _event_frequency.RECURRENCE_THRESHOLD_NUMERATOR,
            "recurrence_denominator": _event_frequency.RECURRENCE_THRESHOLD_DENOMINATOR,
        }
        artifacts = {
            key: outputs[key]
            for key in [
                "sample_dual_boundary_usage",
                "tumor_matched_normal_carrier",
                "kwok_comparator",
            ]
        }
        artifacts["recurrent_frequency"] = work_root / CHECKPOINT_FILENAMES["recurrent_frequency"]
        saved = _resume.reusable_step(
            work_root,
            phase,
            dependencies,
            parameters,
            artifacts,
            recompute=phase in recompute_steps,
        )
        if saved:
            tumor = {key: None for key in TUMOR_STREAM_CONTRACTS}
            tumor["recurrent_frequency"] = pd.read_csv(artifacts["recurrent_frequency"], sep="\t")
            reused_steps.append(phase)
        else:
            tumor_tpm = load_tumor_host_gene_tpm(
                paired, prepared["neo_sj_gene_lineages"].canonical_gene_id.unique()
            )
            sql_phase = "tumor_pair_tables"
            sql_saved = _resume.reusable_step(
                work_root,
                sql_phase,
                dependencies,
                parameters,
                {"duckdb_database": database_path},
                recompute=sql_phase in recompute_steps,
                mutable_outputs=("duckdb_database",),
            )
            if sql_saved:
                import duckdb

                with duckdb.connect(str(database_path), read_only=True) as connection:
                    for table, expected_rows in sql_saved["metadata"]["sql_table_rows"].items():
                        if (
                            connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
                            != expected_rows
                        ):
                            raise ValueError(f"Materialized tumor table row count changed: {table}")
                reused_steps.append(sql_phase)
            else:
                reference_phase = "tumor_sample_references"
                reference_saved = _resume.reusable_step(
                    work_root,
                    reference_phase,
                    dependencies,
                    parameters,
                    {"duckdb_database": database_path},
                    recompute=reference_phase in recompute_steps,
                    mutable_outputs=("duckdb_database",),
                )
                if reference_saved:
                    import duckdb

                    with duckdb.connect(str(database_path), read_only=True) as connection:
                        for table, expected_rows in reference_saved["metadata"][
                            "sql_table_rows"
                        ].items():
                            if (
                                connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
                                != expected_rows
                            ):
                                raise ValueError(
                                    f"Sample-reference table row count changed: {table}"
                                )
                    reused_steps.append(reference_phase)
                else:
                    reference_rows = compute_duckdb_tumor_stage(
                        star_sj_path=outputs["star_sj_standardized"],
                        database_path=database_path,
                        paired=paired,
                        tumor_tpm=tumor_tpm,
                        tumor_reference_junctions=pd.read_csv(
                            dependencies["reference_junctions"], sep="\t"
                        ),
                        memory_limit=DUCKDB_MEMORY_LIMIT,
                        threads=cores,
                        reference_tables_only=True,
                        sample_counts_cache=source_cache_root,
                    )
                    _resume.complete_step(
                        work_root,
                        reference_phase,
                        run_id,
                        dependencies,
                        parameters,
                        {"duckdb_database": database_path},
                        {},
                        {"sql_table_rows": reference_rows},
                    )
                _io.current_phase = sql_phase
                _io.phase_started = time.monotonic()
                sql_rows = compute_duckdb_tumor_stage(
                    star_sj_path=outputs["star_sj_standardized"],
                    database_path=database_path,
                    paired=paired,
                    tumor_tpm=tumor_tpm,
                    tumor_reference_junctions=pd.read_csv(
                        dependencies["reference_junctions"], sep="\t"
                    ),
                    memory_limit=DUCKDB_MEMORY_LIMIT,
                    threads=cores,
                    materialize_only=True,
                    reuse_reference_tables=True,
                )
                _resume.complete_step(
                    work_root,
                    sql_phase,
                    run_id,
                    dependencies,
                    parameters,
                    {"duckdb_database": database_path},
                    {},
                    {"sql_table_rows": sql_rows},
                )
            registry = ContractRegistry(PROJECT_ROOT)
            _io.current_phase = phase
            _io.phase_started = time.monotonic()
            partial_paths = {
                key: artifacts[key].with_suffix(".partial.tsv") for key in TUMOR_STREAM_CONTRACTS
            }
            tumor_rows = {key: 0 for key in TUMOR_STREAM_CONTRACTS}
            frequency_batches = []
            for batch_number, batch in enumerate(
                _event_frequency.iter_materialized_tumor_outputs(
                    database_path,
                    tumor_tpm,
                    paired.patient_id.nunique(),
                    batch_lineages=TUMOR_BATCH_LINEAGES,
                    memory_limit=DUCKDB_MEMORY_LIMIT,
                    threads=cores,
                )
            ):
                for key, contract_id in TUMOR_STREAM_CONTRACTS.items():
                    _validate_contract_table(registry, contract_id, batch[key])
                    _subset_cache.write_tsv_batch(
                        batch[key], partial_paths[key], append=batch_number != 0
                    )
                    tumor_rows[key] += len(batch[key])
                frequency_batches.append(batch["recurrent_frequency"])
                del batch
            tumor = {key: None for key in TUMOR_STREAM_CONTRACTS}
            tumor["recurrent_frequency"] = pd.concat(frequency_batches, ignore_index=True)
            if tumor["recurrent_frequency"].neo_sj_gene_lineage_id.duplicated().any():
                raise ValueError("A lineage appeared in multiple tumor batches")
            if len(tumor["recurrent_frequency"]) != len(prepared["neo_sj_gene_lineages"]):
                raise ValueError("Tumor batches did not cover all eligible lineages")
            for key, path in partial_paths.items():
                path.replace(artifacts[key])
            write_tsv_atomic(tumor["recurrent_frequency"], artifacts["recurrent_frequency"])
            tumor_rows["recurrent_frequency"] = len(tumor["recurrent_frequency"])
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                dependencies,
                parameters,
                artifacts,
                tumor_rows,
                {
                    "patient_table_contract_qc": "all_complete_lineage_batches_pass",
                    "batch_lineages": TUMOR_BATCH_LINEAGES,
                },
            )
            del tumor_tpm, frequency_batches
        tumor_output_rows = saved["rows"]
        checkpoint_rows.update(saved["rows"])

        phase = "gtex_normal_tissue"
        dependencies = {
            **gtex_raw_paths,
            "manifest": gtex_manifest,
            "scope": gtex_metadata,
            "policy": policy_path,
            "recurrent": work_root / CHECKPOINT_FILENAMES["recurrent_frequency"],
            "prepared_checkpoint": _resume.step_marker(work_root, "duckdb_cohort_tables"),
            "gtf_dictionary": outputs["gencode_junction_dictionary"],
        }
        parameters = {
            "definition": "full_GTF_sample_max_UNIQUE_SAMPID_per_tissue_v1",
            "reads": _gtexv2.MIN_READS,
            "depth": _gtexv2.MIN_DEPTH,
            "usage": _gtexv2.MIN_USAGE,
            "rounding": _gtexv2.USAGE_DECIMALS,
            "psr_denominator": _gtexv2.PSR_DENOMINATOR,
            "ignored_tissues": sorted(_gtexv2.IGNORED_TISSUES),
            "write_full_record_calls": _gtexv2.WRITE_FULL_RECORD_CALLS,
        }
        artifacts = {key: outputs[key] for key in ["gtex_sample_positive", "gtex_tissue_risk"]}
        artifacts["recurrent_normal_retained"] = (
            work_root / CHECKPOINT_FILENAMES["recurrent_normal_retained"]
        )
        saved = _resume.reusable_step(
            work_root,
            phase,
            dependencies,
            parameters,
            artifacts,
            recompute=phase in recompute_steps,
        )
        if saved:
            gtex = {key: pd.read_csv(path, sep="\t") for key, path in artifacts.items()}
            reused_steps.append(phase)
        else:
            gtex = compute_gtex_stage(
                gtex_manifest,
                gtex_raw_root,
                gtex_record_scope,
                prepared["neo_sj_gene_lineages"],
                tumor["recurrent_frequency"],
                junction_dictionary,
                work_root / "gtexv2",
                threads=cores,
                legacy_root=legacy_gtex_root,
            )
            for key, path in artifacts.items():
                write_tsv_atomic(gtex[key], path)
            saved = _resume.complete_step(
                work_root,
                phase,
                run_id,
                dependencies,
                parameters,
                artifacts,
                {key: len(gtex[key]) for key in artifacts},
            )
        checkpoint_rows.update(saved["rows"])
        phase_started = time.perf_counter()
        registry = ContractRegistry(PROJECT_ROOT)
        star_contract = registry.artifact("splicing_star_sj_standardized")
        if registry.key_fields(star_contract.primary_key_id) != ("source_record_locator",):
            raise ValueError("STAR final QC requires the registered source-record locator key")
        star_header = list(pd.read_csv(outputs["star_sj_standardized"], sep="\t", nrows=0).columns)
        registry.validate_table_key_schema("splicing_star_sj_standardized", star_header, [])
        phase = "star_final_qc"
        dependencies = {"star": outputs["star_sj_standardized"]}
        parameters = {"definition": "nonblank_unique_locator_unicode_strip_and_strand_v1"}
        artifacts = {"strand_exclusions": work_root / "star_strand_exclusions.tsv"}
        saved = _resume.reusable_step(
            work_root,
            phase,
            dependencies,
            parameters,
            artifacts,
            recompute=phase in recompute_steps,
        )
        if saved:
            strand_exclusions = pd.read_csv(artifacts["strand_exclusions"], sep="\t")
            validated_star_rows = saved["metadata"]["validated_star_rows"]
            reused_steps.append(phase)
        elif shared is not None:
            metadata = _resume.copy_shared_outputs(shared, phase, artifacts)
            strand_exclusions = pd.read_csv(artifacts["strand_exclusions"], sep="\t")
            validated_star_rows = int(metadata["validated_star_rows"])
            _resume.complete_step(
                work_root,
                phase,
                run_id,
                dependencies,
                parameters,
                artifacts,
                {"strand_exclusions": len(strand_exclusions)},
                metadata,
            )
            reused_steps.append("shared_star_final_qc")
        else:
            strand_exclusions, validated_star_rows = ambiguous_strand_exclusions(
                outputs["star_sj_standardized"],
                memory_limit=FINAL_QC_MEMORY_LIMIT,
                threads=cores,
                temporary_directory=work_root / "duckdb_final_qc_spill",
            )
            write_tsv_atomic(strand_exclusions, artifacts["strand_exclusions"])
            _resume.complete_step(
                work_root,
                phase,
                run_id,
                dependencies,
                parameters,
                artifacts,
                {"strand_exclusions": len(strand_exclusions)},
                {"validated_star_rows": validated_star_rows},
            )
        if validated_star_rows != int(star_summary["row_count"]):
            raise ValueError("STAR final QC row count differs from sealed source checkpoint")
        phase_started = _report_phase(run_id, "source_key_and_strand_qc", phase_started)
        _io.current_phase = "formal_table_assembly_and_validation"
        _io.phase_started = time.monotonic()
        print(json.dumps({"phase": _io.current_phase, "action": "START"}), flush=True)
        technical_exclusions = pd.concat(
            [
                extract_duckdb_exclusions(database_path, TUMOR_MIN_READS),
                strand_exclusions,
            ],
            ignore_index=True,
        )
        formal = build_formal_s0_tables(
            prepared["neo_sj_gene_lineages"],
            tumor["recurrent_frequency"],
            gtex["recurrent_normal_retained"],
            cohort_id=str(paired["cohort_id"].iloc[0]),
            technical_exclusions=technical_exclusions,
        )
        formal["qc"] = pd.concat(
            [
                formal["qc"],
                build_competitor_admission_qc(
                    prepared["boundary_competitor_set"],
                    prepared["boundary_competitor_admission_audit"],
                ),
            ],
            ignore_index=True,
        )

        for contract_id, table_id, output_id in (
            (
                "common_event_frequency",
                "event_frequency_master",
                "event_frequency_master",
            ),
            ("common_event_membership", "event_membership", "event_membership"),
            ("common_s0_exclusion", "exclusion_audit", "exclusion_audit"),
            ("common_s0_qc", "qc", "s0_qc"),
        ):
            table = formal[table_id]
            registry.validate_declared_columns(list(table.columns), label=contract_id)
            _validate_contract_table(registry, contract_id, table)
            write_tsv_atomic(table, outputs[output_id])
        supporting = {
            "retained_lineage_master": formal["retained_lineage_master"],
            "boundary_competitor_set": prepared["boundary_competitor_set"],
            "sample_dual_boundary_usage": tumor["sample_dual_boundary_usage"],
            "tumor_matched_normal_carrier": tumor["tumor_matched_normal_carrier"],
            "gtex_sample_positive": gtex["gtex_sample_positive"],
            "gtex_tissue_risk": gtex["gtex_tissue_risk"],
            "kwok_comparator": tumor["kwok_comparator"],
            "boundary_competitor_admission_audit": prepared["boundary_competitor_admission_audit"],
        }
        supporting_contracts = {
            "retained_lineage_master": "splicing_retained_lineage_master",
            "boundary_competitor_set": "splicing_boundary_competitor_set",
            "sample_dual_boundary_usage": "splicing_sample_dual_boundary_usage",
            "tumor_matched_normal_carrier": "splicing_tumor_matched_normal_carrier",
            "gtex_sample_positive": "splicing_gtex_sample_positive",
            "gtex_tissue_risk": "splicing_gtex_tissue_risk",
            "kwok_comparator": "splicing_kwok_comparator",
            "boundary_competitor_admission_audit": ("splicing_boundary_competitor_admission_audit"),
        }
        checkpointed_supporting_ids = {
            "sample_dual_boundary_usage",
            "tumor_matched_normal_carrier",
            "gtex_sample_positive",
            "gtex_tissue_risk",
            "kwok_comparator",
        }
        for output_id, table in supporting.items():
            if output_id in TUMOR_STREAM_CONTRACTS:
                continue  # Full tables were validated before the batch checkpoint was sealed.
            _validate_contract_table(
                registry,
                supporting_contracts[output_id],
                table,
            )
            if output_id not in checkpointed_supporting_ids:
                write_tsv_atomic(table, outputs[output_id])
        source_tables = {
            "gene_transcript_index": feature_index,
            "gencode_junction_dictionary": junction_dictionary,
            "paired_sample_manifest": paired,
            "gtex_sample_tissue_manifest": gtex_samples,
        }
        for output_id, contract_id in (
            ("gene_transcript_index", "splicing_gene_transcript_index"),
            ("gencode_junction_dictionary", "splicing_gencode_junction_dictionary"),
            ("paired_sample_manifest", "splicing_paired_sample_manifest"),
            ("gtex_sample_tissue_manifest", "splicing_gtex_sample_tissue_manifest"),
        ):
            _validate_contract_table(registry, contract_id, source_tables[output_id])
        phase_started = _report_phase(run_id, "contract_validation_and_export", phase_started)

        n_pass = len(formal["event_frequency_master"])
        n_lineage_input = len(prepared["neo_sj_gene_lineages"])
        n_fail = int(prepared["neo_sj_gene_lineages"]["competitor_status"].ne("eligible").sum())
        if n_lineage_input != n_pass + n_fail:
            raise ValueError("S0 lineage-level input/pass/fail count flow is not closed")
        n_recurrent = int(tumor["recurrent_frequency"]["recurrent"].sum())
        n_retained = int(formal["retained_lineage_master"]["retained_for_s3"].sum())
        output_row_counts = {
            "event_frequency_master": len(formal["event_frequency_master"]),
            "event_membership": len(formal["event_membership"]),
            "exclusion_audit": len(formal["exclusion_audit"]),
            "s0_qc": len(formal["qc"]),
            "retained_lineage_master": len(formal["retained_lineage_master"]),
            "gene_transcript_index": len(feature_index),
            "gencode_junction_dictionary": len(junction_dictionary),
            "paired_sample_manifest": len(paired),
            "star_sj_standardized": int(star_summary["row_count"]),
            **{
                output_id: tumor_output_rows[output_id]
                if output_id in TUMOR_STREAM_CONTRACTS
                else len(table)
                for output_id, table in supporting.items()
            },
            "gtex_sample_tissue_manifest": len(gtex_samples),
        }
        if set(output_row_counts) != set(outputs):
            raise ValueError("S0 output row-count inventory is not closed")
        warnings = [
            {
                "run_id": run_id,
                "source_id": "Annotated_SJ",
                "stage_id": STAGE_ID,
                "step_id": "matched_normal_rule",
                "warning_code": "normal_positive_three_condition_rule",
                "warning_message": f"matched Normal positive requires unique reads>={_event_frequency.GTEX_MIN_READS}, depth>={_event_frequency.GTEX_MIN_DEPTH}, round(Usage,4)>=1%; non-positive is not proof of biological absence",
            },
            {
                "run_id": run_id,
                "source_id": "Annotated_SJ",
                "stage_id": STAGE_ID,
                "step_id": "kwok_comparator",
                "warning_code": "audit_only",
                "warning_message": "Per-sample maximum annotated-overlap Usage defines carrier; dual-boundary values are historical comparison only",
            },
        ]
        if execution_mode == "resume":
            warnings.append(
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_id": "supported_resume",
                    "warning_code": "validated_checkpoint_reuse",
                    "warning_message": (
                        "Stable outputs reused after per-step input/parameter checks; "
                        f"steps={reused_steps}"
                    ),
                }
            )
        write_stage_evidence(
            project_root=PROJECT_ROOT,
            stage_root=stage_root,
            run_id=run_id,
            stage_id=STAGE_ID,
            started_at_epoch=started,
            input_paths=input_paths,
            output_paths=outputs,
            counts_by_source={
                "Annotated_SJ": {
                    "counting_grain": "neo_sj_gene_lineage",
                    "n_input": n_lineage_input,
                    "n_pass": n_pass,
                    "n_fail": n_fail,
                    "n_unique_events": formal["event_frequency_master"]["event_id"].nunique(),
                    "n_unique_contexts": 0,
                    "n_unique_peptides": 0,
                }
            },
            count_flow=[
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 1,
                    "step_id": "strict_pair_manifest_samples",
                    "record_grain": "registered_sample",
                    "record_count": len(paired),
                },
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 2,
                    "step_id": "standardized_STAR_SJ_rows",
                    "record_grain": "source_sj_row",
                    "record_count": star_summary["row_count"],
                },
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 3,
                    "step_id": "unique_observed_physical_junctions",
                    "record_grain": "physical_junction",
                    "record_count": len(prepared["observed_junctions"]),
                },
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 4,
                    "step_id": "mapped_neo_sj_gene_lineages",
                    "record_grain": "neo_sj_gene_lineage",
                    "record_count": n_lineage_input,
                },
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 5,
                    "step_id": "kwok_mapped_eligible_lineages",
                    "record_grain": "neo_sj_gene_lineage",
                    "record_count": n_pass,
                },
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 6,
                    "step_id": "kwok_mapping_ineligible_lineages",
                    "record_grain": "neo_sj_gene_lineage",
                    "record_count": n_fail,
                },
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 7,
                    "step_id": "recurrent_lineages_ge_0_10",
                    "record_grain": "neo_sj_gene_lineage",
                    "record_count": n_recurrent,
                },
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 8,
                    "step_id": "gtex_policy_retained_lineages",
                    "record_grain": "neo_sj_gene_lineage",
                    "record_count": n_retained,
                },
                {
                    "run_id": run_id,
                    "source_id": "Annotated_SJ",
                    "stage_id": STAGE_ID,
                    "step_order": 9,
                    "step_id": "explicit_exclusion_audit_records",
                    "record_grain": "mixed_explicitly_labeled_locator",
                    "record_count": len(formal["exclusion_audit"]),
                },
            ],
            warnings=warnings,
            output_row_counts=output_row_counts,
        )
        phase_started = _report_phase(run_id, "evidence_and_output_manifest", phase_started)
        post_input_manifest = stage_root / "logs" / "04_input_manifest.tsv"
        _io.current_phase = "completion_checks"
        _io.phase_started = time.monotonic()
        if (
            validate_input_manifest_snapshots(pre_input_manifest, post_input_manifest)
            != pre_input_count
        ):
            raise ValueError("S0 pre/post input snapshot row counts differ")
        _output_manifest = stage_root / "logs" / "05_output_manifest.tsv"
        if formal["qc"]["status"].eq("fail").any():
            raise RuntimeError("Annotated_SJ S0 blocking QC failed")
        state.complete(
            {
                "blocking_qc_status": "pass",
                "method_version": METHOD_VERSION,
                "transcript_tpm_gate": "tumor_reference_scope_only_any_study_median_TPM>=10",
                "tumor_reference_annotation_scope": "expressed_strict_PC_nonmitochondrial_transcript_exact_junctions",
                "normal_reference_annotation_scope": "full_GENCODE_v49_all_biotypes_physical_junctions",
                "reference_expression_study_sample_counts": checkpoint_metadata[
                    "reference_expression_study_sample_counts"
                ],
                "reference_scope_row_counts": checkpoint_metadata["reference_scope_row_counts"],
                "reference_transcript_median_tpm_threshold": _reference_scope.MIN_TRANSCRIPT_MEDIAN_TPM,
                "reference_scope_evidence_work_root": str(work_root / "tumor_reference_scope"),
                "reference_tie_break": "intron_start_then_intron_end_then_junction_id_ascending",
                "tumor_reference_selection": "per_sample_max_unique_reads",
                "matched_normal_reference_selection": "independent_per_sample_max_unique_reads",
                "gtex_reference_selection": "independent_per_processing_record_max_unique_reads",
                "per_sample_gene_tpm_gate": "tumor_host_gene_TPM>10_only",
                "usage_formula": "round(target_unique_reads/(target_unique_reads+dominant_annotated_overlap_unique_reads),4)",
                "usage_rounding_decimals": _event_frequency.USAGE_DECIMALS,
                "reference_overlap_rule": "annotated_start<target_end AND target_start<annotated_end",
                "normal_positive_rule": f"reads>={_event_frequency.GTEX_MIN_READS} AND depth>={_event_frequency.GTEX_MIN_DEPTH} AND round(usage,4)>=0.01",
                "gtex_reference": "Snaptron_gtexv2_recount3_UNIQUE_primary_tissues",
                "gtex_ignored_tissues": ["Testis"],
                "gtex_retention_rule": "each_non_Testis_parent_tissue_PSR<0.01",
                "gtex_evidence_work_root": str(work_root / "gtexv2"),
                "pre_run_input_manifest_sha256": "not_computed",
                "input_manifest_sha256": "not_computed",
                "output_manifest_sha256": "not_computed",
                "gtf_sha256": "not_computed",
                "registered_pair_manifest_sha256": "not_computed",
                "patient_count": int(paired["patient_id"].nunique()),
                "sample_count": int(len(paired)),
                "cohort_id": str(paired["cohort_id"].iloc[0]),
                "manifest_id": str(paired["manifest_id"].iloc[0]),
                "recurrence_min_rate": RECURRENCE_MIN_RATE,
                "recurrence_operator": ">=",
                "recurrence_counting_unit": "qualified_paired_patient",
                "input_snapshot_artifact_count": pre_input_count,
                "execution_mode": execution_mode,
                "reused_steps": reused_steps,
                "shared_source_run_id": shared["source_run_id"] if shared else "",
                "persistent_work_root": str(work_root),
                "output_mode": "direct_stable_files",
                "resumed_from_phase": resume_phase or "not_applicable",
                "resume_attempt_count": resume_attempt_count,
                **star_standardization_metadata,
            }
        )
    (stage_root / "logs/run_summary.txt").write_text(
        f"run_id={run_id}\nstatus=complete\nmode={execution_mode}\nreused_steps={','.join(reused_steps)}\n"
        f"elapsed_seconds={time.time() - started:.3f}\n",
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "run_id": run_id,
                "status": "complete",
                "execution_mode": execution_mode,
                "reused_steps": reused_steps,
                "shared_source_run_id": shared["source_run_id"] if shared else "",
                "persistent_work_root": str(work_root),
                "output_mode": "direct_stable_files",
            },
            sort_keys=True,
        )
    )
    return 0


def main() -> int:
    with _runtime.terminal_and_log(PROJECT_ROOT / OUTPUT_ROOT_REL / "logs" / "S0.log"):
        return _run_s0()


if __name__ == "__main__":
    raise SystemExit(main())
