# Biological logic | Annotated splice junctions | S0 Event frequency
# Check that prior observations belong to the declared STAR samples and
# normal-reference inputs before reuse.
# Shared source counts still require the annotated branch's own exact carrier mapping and
# target-excluding competitor sets.
# A previous neojunction call is not an annotated-junction decision.

"""10: Fail-closed checkpoints and supported resume for Annotated_SJ S0."""

from __future__ import annotations

import json
import os
import re
import time
import shutil
from collections.abc import Mapping
from datetime import datetime, timezone
from importlib import import_module
from pathlib import Path

import pandas as pd

_io = import_module("01_io")
write_tsv_atomic = _io.write_tsv_atomic


# ======================== PARAMETERS ========================
RESUME_RUN_ID_ENV = "ANNOTATED_SJ_S0_RESUME_RUN_ID"
CHECKPOINT_VERSION = 2
CHECKPOINT_PHASES = (
    "source_standardization",
    "duckdb_cohort_tables",
    "tumor_pair_frequency",
    "gtex_normal_tissue",
)
RUN_ID_PATTERN = re.compile(r"^[0-9]{8}T[0-9]{6}Z_annotated_sj_[0-9]+$")
STEP_CHECKPOINT_VERSION = 1
PERSISTED_TABLE_COLUMNS = {
    "neo_sj_gene_lineages": {
        "neo_sj_gene_lineage_id",
        "neo_sj_id",
        "junction_id",
        "canonical_gene_id",
        "canonical_gene_name",
        "observed_sample_count",
    },
    "boundary_competitor_set": {
        "neo_sj_gene_lineage_id",
        "boundary_side",
        "competitor_junction_id",
        "competitor_gtf_annotation_status",
        "competitor_gene_relation_status",
    },
    "boundary_competitor_admission_audit": {
        "neo_sj_gene_lineage_id",
        "boundary_side",
        "competitor_junction_id",
        "competitor_admitted",
    },
    "observed_junctions": {
        "junction_id",
        "tumor_total_unique_reads",
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "observed_sample_count",
    },
    "transcript_spans": {
        "chromosome",
        "strand",
        "transcript_start",
        "transcript_end",
        "canonical_gene_id",
        "transcript_id",
    },
}
PREPARED_RESULT_COLUMNS = {
    **{
        table_id: columns
        for table_id, columns in PERSISTED_TABLE_COLUMNS.items()
        if table_id != "transcript_spans"
    },
    "neo_sj_gene_lineages": {
        *PERSISTED_TABLE_COLUMNS["neo_sj_gene_lineages"],
        "competitor_count",
        "annotated_competitor_count",
        "competitor_status",
    },
}
# ============================================================


def file_metadata(paths: Mapping[str, Path]) -> dict[str, dict[str, object]]:
    """Record paths, sizes and modification times; never hash scientific tables."""
    result = {}
    for key, value in sorted(paths.items()):
        path = Path(value).resolve()
        stat = path.stat()
        result[key] = {"path": str(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}
    return result


def step_marker(work_root: Path, phase: str) -> Path:
    return Path(work_root) / "checkpoints" / f"{phase}.json"


def admit_shared_s0(
    source_root: Path,
    star_inputs: Mapping[str, Path],
    expression_inputs: Mapping[str, Path],
    gtex_inputs: Mapping[str, Path],
) -> dict:
    """Admit only input-independent observations from a completed original S0.

    Filtered events, carrier calls and tissue positivity are never shared.
    The original directory remains read-only throughout the branch run.
    """
    root = Path(source_root).resolve()
    if any((root / name).exists() for name in (".running", ".failed")):
        raise ValueError("Shared S0 is running or failed")
    done = json.loads((root / ".done").read_text(encoding="utf-8"))
    if done.get("status") != "complete" or done.get("blocking_qc_status") != "pass":
        raise ValueError("Shared S0 must have completed passing QC")
    work = Path(done["persistent_work_root"]).resolve()
    completed_ns = int(datetime.fromisoformat(done["completed_at_utc"]).timestamp() * 1e9)
    checkpoints = {
        phase: json.loads(step_marker(work, phase).read_text(encoding="utf-8"))
        for phase in (
            "star_standardization",
            "tumor_reference_expression",
            "duckdb_cohort_tables",
            "star_final_qc",
        )
    }
    expected = {
        "star_standardization": {"definition": "full_gtf_annotation_unique_counts_v1"},
        "tumor_reference_expression": {
            "definition": "any_study_strict_PC_nonmt_exact_junctions_v1",
            "median_tpm": 10.0,
        },
        "star_final_qc": {"definition": "nonblank_unique_locator_unicode_strip_and_strand_v1"},
    }
    for phase, parameters in expected.items():
        if checkpoints[phase]["parameters"] != parameters:
            raise ValueError(f"Shared S0 method mismatch: {phase}")
    for phase, inputs in (
        ("star_standardization", star_inputs),
        ("tumor_reference_expression", expression_inputs),
    ):
        current = file_metadata(inputs)
        recorded = checkpoints[phase]["inputs"]
        for key, info in current.items():
            if recorded.get(key) != info:
                raise ValueError(f"Shared S0 raw input changed: {phase}:{key}")
    outputs = {}
    for phase in ("star_standardization", "tumor_reference_expression", "star_final_qc"):
        for key, info in checkpoints[phase]["outputs"].items():
            path = Path(info["path"])
            if file_metadata({key: path})[key] != info:
                raise ValueError(f"Shared S0 cached artifact changed: {key}")
            outputs[key] = path
    star = outputs["star_sj_standardized"]
    for phase in ("duckdb_cohort_tables", "star_final_qc"):
        recorded_star = next(
            info
            for info in checkpoints[phase]["inputs"].values()
            if Path(info["path"]).resolve() == star.resolve()
        )
        if recorded_star != file_metadata({"star": star})["star"]:
            raise ValueError(f"Shared S0 observation/QC belongs to another STAR table: {phase}")
    database = work / "splicing_s0.duckdb"
    if not database.is_file() or database.stat().st_mtime_ns > completed_ns:
        raise ValueError("Shared observation database changed after S0 completion")
    # The database is mutable during its original run; its initial prepared size
    # is not its final size. Bind it to the completed run and exact STAR source.
    prior = pd.read_csv(root / "logs/00_pre_run_input_manifest.tsv", sep="\t", dtype=str).set_index(
        "artifact_id"
    )
    project_root = root.parents[3]
    for key, info in file_metadata(gtex_inputs).items():
        if key not in prior.index:
            raise ValueError(f"Shared GTEx provenance missing: {key}")
        path = Path(prior.loc[key, "artifact_path"])
        path = path if path.is_absolute() else project_root / path
        if (
            str(path.resolve()) != info["path"]
            or int(prior.loc[key, "file_size_bytes"]) != info["size"]
            or info["mtime_ns"] > completed_ns
        ):
            raise ValueError(f"Shared GTEx raw input changed: {key}")
    gtex_root = Path(done["gtex_evidence_work_root"])
    gtex_files = {p.name: p for p in gtex_root.glob("*.npz")}
    gtex_files["query"] = gtex_root / "gtexv2_query.tsv"
    if not gtex_files or any(
        not p.is_file() or p.stat().st_mtime_ns > completed_ns for p in gtex_files.values()
    ):
        raise ValueError("Shared GTEx count cache changed after completion")
    return {
        "source_root": root,
        "source_run_id": done["run_id"],
        "source_done": root / ".done",
        "work_root": work,
        "observed_database": database,
        "outputs": outputs,
        "checkpoints": checkpoints,
        "gtex_root": gtex_root,
        "gtex_files": gtex_files,
        "verified_raw_input_count": len(star_inputs) + len(expression_inputs) + len(gtex_inputs),
    }


def copy_shared_outputs(shared: dict, phase: str, destinations: Mapping[str, Path]) -> dict:
    """Copy small independent tables; the large STAR table is referenced read-only."""
    original = shared["checkpoints"][phase]
    for key, destination in destinations.items():
        source = shared["outputs"][key]
        if Path(destination).resolve() == source.resolve():
            raise ValueError("Shared source must not be used as a writable destination")
        Path(destination).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
    return {
        **original.get("metadata", {}),
        "shared_source_run_id": shared["source_run_id"],
        "shared_source_phase": phase,
    }


def reusable_step(
    work_root: Path,
    phase: str,
    inputs: Mapping[str, Path],
    parameters: Mapping[str, object],
    outputs: Mapping[str, Path],
    *,
    recompute: bool = False,
    mutable_outputs: tuple[str, ...] = (),
) -> dict | None:
    """Explicitly report why one scientific step is reused or recomputed."""
    _io.current_phase = phase
    _io.phase_started = time.monotonic()
    marker = step_marker(work_root, phase)
    reason = "explicit_recompute" if recompute else "checkpoint_absent"
    payload = None
    if marker.is_file() and not recompute:
        payload = json.loads(marker.read_text(encoding="utf-8"))
        if payload.get("version") != STEP_CHECKPOINT_VERSION:
            reason = "checkpoint_version_changed"
        elif payload.get("inputs") != file_metadata(inputs):
            reason = "input_path_size_or_mtime_changed"
        elif payload.get("parameters") != dict(parameters):
            reason = "step_parameters_changed"
        elif set(payload.get("outputs", {})) != set(outputs):
            reason = "output_inventory_changed"
        else:
            reason = "validated_inputs_parameters_outputs"
            for key, path in outputs.items():
                recorded = payload["outputs"][key]
                if not Path(path).is_file():
                    reason = f"output_missing:{key}"
                    break
                observed = file_metadata({key: path})[key]
                if (key not in mutable_outputs and observed != recorded) or observed[
                    "path"
                ] != recorded["path"]:
                    reason = f"output_changed:{key}"
                    break
    reuse = reason == "validated_inputs_parameters_outputs"
    print(
        json.dumps(
            {
                "time": datetime.now(timezone.utc).isoformat(),
                "phase": phase,
                "action": "REUSE" if reuse else "COMPUTE",
                "reason": reason,
            },
            ensure_ascii=False,
        ),
        flush=True,
    )
    if reuse:
        for key, path in outputs.items():
            print(
                json.dumps(
                    {
                        "phase": phase,
                        "action": "OUTPUT_REUSED",
                        "artifact": key,
                        "path": str(path),
                        "rows": payload.get("rows", {}).get(key, "not_applicable"),
                        "bytes": Path(path).stat().st_size,
                    },
                    ensure_ascii=False,
                ),
                flush=True,
            )
        return payload
    # An interrupted overwrite must never leave a valid completion marker.
    marker.unlink(missing_ok=True)
    return None


def complete_step(
    work_root: Path,
    phase: str,
    run_id: str,
    inputs: Mapping[str, Path],
    parameters: Mapping[str, object],
    outputs: Mapping[str, Path],
    rows: Mapping[str, int],
    metadata: Mapping[str, object] | None = None,
) -> dict:
    payload = {
        "version": STEP_CHECKPOINT_VERSION,
        "run_id": run_id,
        "phase": phase,
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "inputs": file_metadata(inputs),
        "parameters": dict(parameters),
        "outputs": file_metadata(outputs),
        "rows": dict(rows),
        "metadata": dict(metadata or {}),
    }
    marker = step_marker(work_root, phase)
    marker.parent.mkdir(parents=True, exist_ok=True)
    _io.write_json_atomic(payload, marker)
    for key, path in outputs.items():
        print(
            json.dumps(
                {
                    "phase": phase,
                    "action": "OUTPUT_COMPLETE",
                    "artifact": key,
                    "path": str(path),
                    "rows": rows.get(key, "not_applicable"),
                    "bytes": Path(path).stat().st_size,
                },
                ensure_ascii=False,
            ),
            flush=True,
        )
    print(
        json.dumps(
            {
                "time": payload["completed_at_utc"],
                "phase": phase,
                "action": "STEP_COMPLETE",
                "checkpoint": str(marker),
            }
        ),
        flush=True,
    )
    _io.current_phase = "between_steps"
    return payload


def adopt_published_star(
    project_root: Path,
    output_root: Path,
    work_root: Path,
    run_id: str,
    inputs: Mapping[str, Path],
    parameters: Mapping[str, object],
    outputs: Mapping[str, Path],
) -> None:
    """Register the known completed STAR table in place, after checking its provenance."""
    if step_marker(work_root, "star_standardization").exists():
        return
    done_path = output_root / ".done"
    old_inputs = output_root / "logs" / "00_pre_run_input_manifest.tsv"
    old_outputs = output_root / "logs" / "05_output_manifest.tsv"
    if not all(path.is_file() for path in [done_path, old_inputs, old_outputs]):
        return
    done = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        done.get("method_version") != "kwok_gtExv2_normal10_20_usage_gt1_testis_ignored"
        or done.get("blocking_qc_status") != "pass"
    ):
        print(
            "STAR legacy adoption skipped: no recognized completed/QC-passed source generation",
            flush=True,
        )
        return
    before = pd.read_csv(old_inputs, sep="\t").set_index("artifact_id")
    completion_ns = int(datetime.fromisoformat(done["completed_at_utc"]).timestamp() * 1e9)
    for key, path in inputs.items():
        path = Path(path).resolve()
        if key not in before.index:
            print(f"STAR legacy adoption skipped: missing input provenance {key}", flush=True)
            return
        prior = Path(str(before.loc[key, "artifact_path"]))
        prior = prior.resolve() if prior.is_absolute() else (project_root / prior).resolve()
        if (
            prior != path
            or path.stat().st_size != int(before.loc[key, "file_size_bytes"])
            or path.stat().st_mtime_ns > completion_ns
        ):
            print(f"STAR legacy adoption skipped: changed input {key}", flush=True)
            return
    inventory = pd.read_csv(old_outputs, sep="\t").set_index("artifact_id")
    output = outputs["star_sj_standardized"]
    if (
        not output.is_file()
        or output.stat().st_size != int(inventory.loc["star_sj_standardized", "file_size_bytes"])
        or output.stat().st_mtime_ns > completion_ns
    ):
        print("STAR legacy adoption skipped: published output changed", flush=True)
        return
    rows = {"star_sj_standardized": int(inventory.loc["star_sj_standardized", "row_count"])}
    print(
        json.dumps(
            {
                "phase": "star_standardization",
                "action": "ADOPT_EXISTING",
                "source_run_id": done["run_id"],
                "path": str(output),
                "rows": rows["star_sj_standardized"],
                "reason": "same_registered_inputs_size_precompletion_mtime_and_prior_blocking_QC_pass",
            }
        ),
        flush=True,
    )
    complete_step(
        work_root,
        "star_standardization",
        run_id,
        inputs,
        parameters,
        outputs,
        rows,
        {
            "adopted_from_run_id": done["run_id"],
            "star_standardization_workers": done.get("star_standardization_workers", 4),
            "star_standardization_execution_mode": "adopted_completed_source",
        },
    )


def published_gtex_context(
    project_root: Path, output_root: Path, work_root: Path, inputs: Mapping[str, Path]
) -> Path | None:
    """Admit existing complete UNIQUE arrays without moving or copying their directory."""
    record = work_root / "legacy_gtex_source.json"
    current = file_metadata(inputs)
    if record.is_file():
        saved = json.loads(record.read_text(encoding="utf-8"))
        files = {key: Path(info["path"]) for key, info in saved["files"].items()}
        if (
            saved["inputs"] == current
            and all(p.is_file() for p in files.values())
            and file_metadata(files) == saved["files"]
        ):
            return Path(saved["root"])
        print(
            "GTEx prior count reuse disabled: input or saved-array provenance changed", flush=True
        )
        return None
    done_path = output_root / ".done"
    inventory_path = output_root / "logs/00_pre_run_input_manifest.tsv"
    if not done_path.is_file() or not inventory_path.is_file():
        return None
    done = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        done.get("blocking_qc_status") != "pass"
        or done.get("method_version") != "kwok_gtExv2_normal10_20_usage_gt1_testis_ignored"
    ):
        return None
    prior = pd.read_csv(inventory_path, sep="\t").set_index("artifact_id")
    completed_ns = int(datetime.fromisoformat(done["completed_at_utc"]).timestamp() * 1e9)
    for key, info in current.items():
        if key not in prior.index:
            return None
        declared = Path(str(prior.loc[key, "artifact_path"]))
        declared = declared if declared.is_absolute() else project_root / declared
        if (
            str(declared.resolve()) != info["path"]
            or int(prior.loc[key, "file_size_bytes"]) != info["size"]
            or info["mtime_ns"] > completed_ns
        ):
            print(f"GTEx prior count reuse disabled: changed {key}", flush=True)
            return None
    root = Path(done["gtex_evidence_work_root"])
    files = {path.name: path for path in root.glob("*.npz")}
    files["query"] = root / "gtexv2_query.tsv"
    if (
        len(files) < 2
        or not all(path.is_file() for path in files.values())
        or any(path.stat().st_mtime_ns > completed_ns for path in files.values())
    ):
        return None
    _io.write_json_atomic(
        {
            "root": str(root),
            "source_run_id": done["run_id"],
            "inputs": current,
            "files": file_metadata(files),
        },
        record,
    )
    print(
        json.dumps(
            {
                "phase": "gtex_UNIQUE_extract",
                "action": "ADMIT_PRIOR_COUNT_SOURCE",
                "root": str(root),
                "source_run_id": done["run_id"],
                "files": len(files),
                "query_coverage": "checked_per_project_before_reuse",
            }
        ),
        flush=True,
    )
    return root


def requested_resume_run_id(
    environ: Mapping[str, str] | None = None,
) -> str:
    """Return one validated resume run ID without adding CLI arguments."""
    runtime_environ = os.environ if environ is None else environ
    run_id = str(runtime_environ.get(RESUME_RUN_ID_ENV, "")).strip()
    if not run_id:
        return ""
    if not RUN_ID_PATTERN.fullmatch(run_id):
        raise ValueError(f"{RESUME_RUN_ID_ENV} must match YYYYMMDDTHHMMSSZ_annotated_sj_PID")
    return run_id


def _require_project_path(project_root: Path, path: Path, label: str) -> Path:
    """Resolve a non-symlink path confined to the project root."""
    project = Path(project_root).resolve()
    candidate = Path(path)
    if candidate.is_symlink():
        raise ValueError(f"S0 resume rejects a symlink {label}: {candidate}")
    resolved = candidate.resolve()
    if resolved != project and project not in resolved.parents:
        raise ValueError(f"S0 resume {label} escapes the project root: {candidate}")
    return resolved


def validate_resume_state(
    project_root: Path,
    stage_root: Path,
    work_root: Path,
    run_id: str,
) -> dict[str, object]:
    """Admit only one failed, inactive, unpublished staging generation."""
    if not RUN_ID_PATTERN.fullmatch(str(run_id)):
        raise ValueError("S0 resume run_id is malformed")
    stage = _require_project_path(project_root, stage_root, "staging root")
    work = _require_project_path(project_root, work_root, "work root")
    if not stage.is_dir() or not work.is_dir():
        raise FileNotFoundError("S0 resume requires existing staging and work roots")
    if (stage / ".running").exists():
        raise RuntimeError("S0 resume is blocked by an existing .running marker")
    if (stage / ".done").exists():
        raise RuntimeError("S0 resume refuses an already completed staging generation")
    failed_path = stage / ".failed"
    if not failed_path.is_file() or failed_path.is_symlink():
        raise FileNotFoundError("S0 resume requires the original .failed evidence")
    try:
        failure = json.loads(failed_path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError) as error:
        raise ValueError("S0 resume .failed evidence is malformed") from error
    if failure.get("run_id") != run_id or failure.get("status") != "failed":
        raise ValueError("S0 resume .failed evidence does not match the run_id")
    return failure


def checkpoint_path(work_root: Path, phase: str) -> Path:
    """Return the stable marker path for one meaningful S0 checkpoint."""
    if phase not in CHECKPOINT_PHASES:
        raise ValueError(f"Unknown S0 checkpoint phase: {phase}")
    ordinal = CHECKPOINT_PHASES.index(phase) + 1
    return Path(work_root) / f"checkpoint_{ordinal:02d}_{phase}.json"


def write_checkpoint(
    project_root: Path,
    work_root: Path,
    run_id: str,
    phase: str,
    artifacts: Mapping[str, tuple[Path, int | None]],
    metadata: Mapping[str, object],
) -> Path:
    """Atomically record one completed phase using fixed paths, sizes and rows."""
    if not RUN_ID_PATTERN.fullmatch(str(run_id)):
        raise ValueError("S0 checkpoint run_id is malformed")
    if not artifacts:
        raise ValueError("S0 checkpoint requires at least one artifact")
    project = Path(project_root).resolve()
    rows: dict[str, dict[str, object]] = {}
    for artifact_id, (path, row_count) in sorted(artifacts.items()):
        resolved = _require_project_path(project, path, f"checkpoint {artifact_id}")
        if not resolved.is_file():
            raise FileNotFoundError(f"S0 checkpoint artifact is missing: {resolved}")
        rows[str(artifact_id)] = {
            "artifact_path": resolved.relative_to(project).as_posix(),
            "file_size_bytes": resolved.stat().st_size,
            "row_count": "not_applicable" if row_count is None else int(row_count),
            "validation_mode": (
                "prepared_duckdb_schema_and_rows"
                if artifact_id == "duckdb_database"
                else "exact_file_size_and_table_rows"
            ),
        }
    payload = {
        "checkpoint_version": CHECKPOINT_VERSION,
        "run_id": run_id,
        "phase": phase,
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "artifacts": rows,
        "metadata": dict(metadata),
    }
    marker = checkpoint_path(work_root, phase)
    temporary = marker.with_suffix(marker.suffix + ".tmp")
    marker.parent.mkdir(parents=True, exist_ok=True)
    try:
        temporary.write_text(
            json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=True) + "\n",
            encoding="utf-8",
            newline="\n",
        )
        temporary.replace(marker)
    finally:
        temporary.unlink(missing_ok=True)
    return marker


def _validate_checkpoint(
    project_root: Path,
    marker_path: Path,
    run_id: str,
    phase: str,
    expected_artifacts: Mapping[str, Path],
) -> dict[str, object]:
    """Validate one marker against caller-owned artifact paths and sizes."""
    marker = _require_project_path(project_root, marker_path, "checkpoint marker")
    if not marker.is_file():
        raise FileNotFoundError(marker)
    try:
        payload = json.loads(marker.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError) as error:
        raise ValueError(f"Malformed S0 checkpoint: {marker}") from error
    if payload.get("checkpoint_version") != CHECKPOINT_VERSION:
        raise ValueError(f"Unsupported S0 checkpoint version: {marker}")
    if payload.get("run_id") != run_id or payload.get("phase") != phase:
        raise ValueError(f"S0 checkpoint identity mismatch: {marker}")
    recorded = payload.get("artifacts")
    if not isinstance(recorded, dict) or set(recorded) != set(expected_artifacts):
        raise ValueError(f"S0 checkpoint artifact inventory mismatch: {marker}")
    project = Path(project_root).resolve()
    for artifact_id, expected_path in expected_artifacts.items():
        details = recorded[artifact_id]
        if not isinstance(details, dict):
            raise ValueError(f"Malformed S0 checkpoint artifact: {artifact_id}")
        expected = _require_project_path(project, expected_path, f"checkpoint {artifact_id}")
        declared = (project / str(details.get("artifact_path", ""))).resolve()
        if declared != expected:
            raise ValueError(f"S0 checkpoint path mismatch: {artifact_id}")
        if not expected.is_file():
            raise FileNotFoundError(f"S0 checkpoint artifact is missing: {expected}")
        validation_mode = details.get("validation_mode")
        expected_mode = (
            "prepared_duckdb_schema_and_rows"
            if artifact_id == "duckdb_database"
            else "exact_file_size_and_table_rows"
        )
        if validation_mode != expected_mode:
            raise ValueError(f"S0 checkpoint validation mode mismatch: {artifact_id}")
        if (
            validation_mode == "exact_file_size_and_table_rows"
            and int(details.get("file_size_bytes", -1)) != expected.stat().st_size
        ):
            raise ValueError(f"S0 checkpoint artifact size changed: {artifact_id}")
    return payload


def select_highest_checkpoint(
    project_root: Path,
    work_root: Path,
    run_id: str,
    expected_by_phase: Mapping[str, Mapping[str, Path]],
) -> tuple[str, dict[str, object]] | None:
    """Select the latest valid marker; fail if an existing marker is invalid."""
    for phase in reversed(CHECKPOINT_PHASES):
        marker = checkpoint_path(work_root, phase)
        if not marker.exists():
            continue
        expected = expected_by_phase.get(phase)
        if expected is None:
            raise ValueError(f"Missing expected artifact inventory for {phase}")
        return phase, _validate_checkpoint(project_root, marker, run_id, phase, expected)
    return None


def checkpoint_row_count(payload: Mapping[str, object], artifact_id: str) -> int:
    """Return one nonnegative TSV row count from a validated checkpoint."""
    artifacts = payload.get("artifacts")
    if not isinstance(artifacts, dict) or artifact_id not in artifacts:
        raise ValueError(f"Checkpoint lacks artifact row count: {artifact_id}")
    details = artifacts[artifact_id]
    if not isinstance(details, dict):
        raise ValueError(f"Checkpoint artifact metadata is malformed: {artifact_id}")
    value = details.get("row_count")
    try:
        observed = int(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Checkpoint row count is not an integer: {artifact_id}") from error
    if observed < 0:
        raise ValueError(f"Checkpoint row count is negative: {artifact_id}")
    return observed


def load_checkpoint_table(
    path: Path,
    payload: Mapping[str, object],
    artifact_id: str,
    required_columns: set[str],
    *,
    dtype: object | None = None,
) -> pd.DataFrame:
    """Load one checkpoint TSV and close its schema and recorded row count."""
    table = pd.read_csv(
        path,
        sep="\t",
        dtype=dtype,
        keep_default_na=False,
    )
    missing = sorted(required_columns - set(table.columns))
    if missing:
        raise ValueError(f"S0 checkpoint {artifact_id} missing columns: {missing}")
    expected_rows = checkpoint_row_count(payload, artifact_id)
    if len(table) != expected_rows:
        raise ValueError(
            f"S0 checkpoint {artifact_id} row count changed: "
            f"expected={expected_rows};observed={len(table)}"
        )
    return table


def load_prepared_duckdb_tables(
    database_path: Path,
    expected_row_counts: Mapping[str, int] | None = None,
) -> dict[str, pd.DataFrame]:
    """Load and validate the four persisted DuckDB cohort tables for resume."""
    try:
        import duckdb
    except ImportError as error:
        raise RuntimeError("duckdb is required for Annotated_SJ S0 resume") from error
    database = Path(database_path)
    if not database.is_file() or database.is_symlink():
        raise FileNotFoundError(f"S0 resume DuckDB checkpoint is missing: {database}")
    connection = duckdb.connect(str(database), read_only=True)
    try:
        available = {str(row[0]) for row in connection.execute("SHOW TABLES").fetchall()}
        missing_tables = sorted(set(PERSISTED_TABLE_COLUMNS) - available)
        if missing_tables:
            raise ValueError(f"S0 resume DuckDB is missing prepared tables: {missing_tables}")
        for table_id, required in PERSISTED_TABLE_COLUMNS.items():
            observed_columns = {
                str(row[1])
                for row in connection.execute(f"PRAGMA table_info('{table_id}')").fetchall()
            }
            missing_columns = sorted(required - observed_columns)
            if missing_columns:
                raise ValueError(
                    f"S0 resume DuckDB table {table_id} missing columns: {missing_columns}"
                )
        queries = {
            "neo_sj_gene_lineages": (
                "SELECT neo.*, "
                "COUNT(competitor.competitor_junction_id) AS competitor_count, "
                "COUNT(competitor.competitor_junction_id) FILTER (WHERE "
                "competitor.competitor_gtf_annotation_status = 'gtf_annotated' "
                "AND competitor.competitor_gene_relation_status = "
                "'gtf_exact_same_gene') AS annotated_competitor_count, "
                "'eligible' AS competitor_status "
                "FROM neo_sj_gene_lineages AS neo LEFT JOIN "
                "boundary_competitor_set AS competitor "
                "USING (neo_sj_gene_lineage_id) GROUP BY ALL "
                "ORDER BY neo_sj_gene_lineage_id"
            ),
            "boundary_competitor_set": (
                "SELECT * FROM boundary_competitor_set ORDER BY "
                "neo_sj_gene_lineage_id, boundary_side, competitor_junction_id"
            ),
            "boundary_competitor_admission_audit": (
                "SELECT * FROM boundary_competitor_admission_audit ORDER BY "
                "neo_sj_gene_lineage_id, boundary_side, competitor_junction_id"
            ),
            "observed_junctions": (
                "SELECT * FROM observed_junctions ORDER BY "
                "chromosome, strand, intron_start_1based, intron_end_1based"
            ),
        }
        tables = {
            table_id: connection.execute(query).fetchdf() for table_id, query in queries.items()
        }
    finally:
        connection.close()
    for table_id, required in PREPARED_RESULT_COLUMNS.items():
        missing = sorted(required - set(tables[table_id].columns))
        if missing:
            raise ValueError(f"S0 resume DuckDB table {table_id} missing columns: {missing}")
    if expected_row_counts is not None:
        normalized_expected = {
            str(table_id): int(row_count) for table_id, row_count in expected_row_counts.items()
        }
        if set(normalized_expected) != set(PREPARED_RESULT_COLUMNS):
            raise ValueError("S0 resume prepared-table row-count inventory is not closed")
        changed = {
            table_id: (normalized_expected[table_id], len(table))
            for table_id, table in tables.items()
            if normalized_expected[table_id] != len(table)
        }
        if changed:
            raise ValueError(f"S0 resume prepared-table row counts changed: {changed}")
    return tables


def prepared_table_row_counts(
    tables: Mapping[str, pd.DataFrame],
) -> dict[str, int]:
    """Close the reusable DuckDB result-table row-count inventory."""
    if set(tables) != set(PREPARED_RESULT_COLUMNS):
        raise ValueError("S0 prepared-table inventory is not closed")
    return {table_id: len(tables[table_id]) for table_id in sorted(tables)}


def checkpoint_prepared_table_row_counts(
    payload: Mapping[str, object],
) -> dict[str, int]:
    """Read the prepared-table counts sealed in a DuckDB-or-later marker."""
    metadata = payload.get("metadata")
    if not isinstance(metadata, dict):
        raise ValueError("S0 checkpoint metadata is malformed")
    row_counts = metadata.get("prepared_table_row_counts")
    if not isinstance(row_counts, dict):
        raise ValueError("S0 checkpoint lacks prepared-table row counts")
    normalized = {str(key): int(value) for key, value in row_counts.items()}
    if set(normalized) != set(PREPARED_RESULT_COLUMNS):
        raise ValueError("S0 checkpoint prepared-table counts are not closed")
    if any(value < 0 for value in normalized.values()):
        raise ValueError("S0 checkpoint prepared-table count is negative")
    return normalized


def record_resume_attempt(
    stage_root: Path,
    run_id: str,
    failure: Mapping[str, object],
    resumed_from_phase: str,
) -> int:
    """Preserve prior failure evidence before StageRunState clears .failed."""
    history_path = Path(stage_root) / "logs" / "00_resume_history.tsv"
    columns = [
        "run_id",
        "resume_attempt",
        "resume_started_at_utc",
        "resumed_from_phase",
        "prior_failed_at_utc",
        "prior_error_type",
        "prior_error_message",
    ]
    if history_path.is_file():
        history = pd.read_csv(history_path, sep="\t", dtype=str, keep_default_na=False)
        if list(history.columns) != columns or set(history["run_id"]) != {run_id}:
            raise ValueError("S0 resume history is malformed or belongs to another run")
    else:
        history = pd.DataFrame(columns=columns)
    attempt = len(history) + 1
    row = pd.DataFrame(
        [
            {
                "run_id": run_id,
                "resume_attempt": attempt,
                "resume_started_at_utc": datetime.now(timezone.utc).isoformat(),
                "resumed_from_phase": resumed_from_phase,
                "prior_failed_at_utc": failure.get("failed_at_utc", ""),
                "prior_error_type": failure.get("error_type", ""),
                "prior_error_message": failure.get("error_message", ""),
            }
        ],
        columns=columns,
    )
    write_tsv_atomic(pd.concat([history, row], ignore_index=True), history_path)
    return attempt


__all__ = [
    "CHECKPOINT_PHASES",
    "RESUME_RUN_ID_ENV",
    "checkpoint_path",
    "checkpoint_prepared_table_row_counts",
    "checkpoint_row_count",
    "load_checkpoint_table",
    "load_prepared_duckdb_tables",
    "prepared_table_row_counts",
    "record_resume_attempt",
    "requested_resume_run_id",
    "select_highest_checkpoint",
    "validate_resume_state",
    "write_checkpoint",
]
