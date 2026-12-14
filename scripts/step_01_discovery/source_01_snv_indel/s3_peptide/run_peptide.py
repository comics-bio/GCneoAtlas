#!/usr/bin/env python3
# Biological logic | SNVs and indels | S3 Peptide generation
# Generate 8–11 aa HLA-I candidates and the separate 13–25 aa HLA-II interface from
# primary altered contexts.
# Reconcile generated and excluded windows by context and length, including contexts
# with no surviving peptide.
# These lengths do not establish HLA binding.

"""Run self-contained SNV/INDEL S3 altered-region peptide generation."""

from __future__ import annotations

from pathlib import Path
import importlib.util
import json
import os
import sys
import time
from collections import Counter
from datetime import datetime, timezone


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S3"
SOURCE_IDS = ("SNV", "INDEL")
HLA_I_LENGTHS = (8, 9, 10, 11)
HLA_II_LENGTHS = tuple(range(13, 26))
S2_ROOT_REL = Path("02_publication_mainline/01_SNV_INDEL/02_output/02_sequence_context")
OUTPUT_ROOT_REL = Path("02_publication_mainline/01_SNV_INDEL/02_output/03_peptide")
PROJECT_ROOT_ENV = "SNV_INDEL_PROJECT_ROOT"
S2_ROOT_ENV = "SNV_INDEL_S2_OUTPUT_ROOT"
S3_ROOT_ENV = "SNV_INDEL_S3_OUTPUT_ROOT"
# =============================================================================


SCRIPT_ROOT = Path(__file__).resolve().parent
DEFAULT_PROJECT_ROOT = SCRIPT_ROOT.parents[3]


def load_local_module(filename: str, module_name: str):
    """Load one numbered S3 component from this directory only."""
    path = (SCRIPT_ROOT / filename).resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Missing SNV/INDEL S3 component: {path}")
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load SNV/INDEL S3 component: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    if Path(module.__file__).resolve() != path:
        raise ImportError(f"Loaded unexpected SNV/INDEL S3 module: {filename}")
    return module


INPUT = load_local_module("01_input_data.py", "snv_indel_s3_input_data")
GENERATION = load_local_module("02_peptide_generation.py", "snv_indel_s3_peptide_generation")
ANALYSIS = load_local_module("03_peptide_analysis.py", "snv_indel_s3_analysis")
OUTPUT = load_local_module("04_stage_output.py", "snv_indel_s3_stage_output")

# Stable APIs retained for the existing source-scoped biological tests.
legacy_success_rows = GENERATION.legacy_success_rows
peptide_rows = GENERATION.peptide_rows
same_transcript_wt_control = ANALYSIS.same_transcript_wt_control
wt_control_completeness_qc = ANALYSIS.wt_control_completeness_qc
build_event_peptide_master = ANALYSIS.build_event_peptide_master
PEPTIDE_COLUMNS = ANALYSIS.PEPTIDE_COLUMNS
EVENT_PEPTIDE_COLUMNS = ANALYSIS.EVENT_PEPTIDE_COLUMNS
OCCURRENCE_COLUMNS = ANALYSIS.OCCURRENCE_COLUMNS
EXCLUSION_COLUMNS = ANALYSIS.EXCLUSION_COLUMNS
QC_COLUMNS = ANALYSIS.QC_COLUMNS
CONTEXT_PARTITION_COLUMNS = ANALYSIS.CONTEXT_PARTITION_COLUMNS


def formalize_tables(
    contexts: list[dict[str, str]],
    generated: list[dict[str, object]],
    excluded: list[dict[str, object]],
    context_lookup: dict[str, dict[str, str]],
):
    """Retain the established test-facing S3 table-building API."""
    return ANALYSIS.formalize_tables(
        contexts,
        generated,
        excluded,
        context_lookup,
        HLA_I_LENGTHS,
        HLA_II_LENGTHS,
        STAGE_ID,
    )


def build_context_partition_audit(
    contexts: list[dict[str, str]],
    occurrences: list[dict[str, object]],
    exclusions: list[dict[str, object]],
):
    """Retain the established test-facing context-partition API."""
    return ANALYSIS.build_context_partition_audit(
        contexts,
        occurrences,
        exclusions,
        HLA_I_LENGTHS,
        HLA_II_LENGTHS,
    )


def stage_paths(
    project_root: Path,
) -> tuple[Path, Path, dict[str, Path], dict[str, Path]]:
    """Resolve formal S2/S3 paths independent of the current working directory."""
    s2_root = Path(os.environ.get(S2_ROOT_ENV, str(project_root / S2_ROOT_REL))).resolve()
    stage_root = Path(os.environ.get(S3_ROOT_ENV, str(project_root / OUTPUT_ROOT_REL))).resolve()
    inputs = {
        "s2_sequence_context_master": s2_root / "01_sequence_context_master.tsv",
        "s2_done": s2_root / ".done",
    }
    outputs = {
        "peptide_master": stage_root / "01_peptide_master.tsv",
        "peptide_occurrence": stage_root / "02_peptide_occurrence.tsv",
        "peptide_exclusion_audit": stage_root / "03_peptide_exclusion_audit.tsv",
        "s3_qc": stage_root / "04_qc.tsv",
        "context_partition_audit": stage_root / "05_context_partition_audit.tsv",
        "event_peptide_master": stage_root / "06_event_peptide_master.tsv",
    }
    return s2_root, stage_root, inputs, outputs


def main() -> int:
    """Execute S3 in one command from 02_project or this code directory."""
    project_root = Path(os.environ.get(PROJECT_ROOT_ENV, str(DEFAULT_PROJECT_ROOT))).resolve()
    s2_root, stage_root, inputs, outputs = stage_paths(project_root)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_snv_indel_{os.getpid()}"
    started_at_epoch = time.time()
    state = OUTPUT.start_stage(stage_root, run_id)
    try:
        contexts, primary_contexts = INPUT.load_inputs(
            s2_root, inputs["s2_sequence_context_master"]
        )
        successful, lookup = GENERATION.legacy_success_rows(primary_contexts)
        hla_i, excluded_i = GENERATION.peptide_rows(successful, HLA_I_LENGTHS, "HLA-I")
        hla_ii, excluded_ii = GENERATION.peptide_rows(successful, HLA_II_LENGTHS, "HLA-II")
        (
            peptide_master,
            occurrences,
            exclusions,
            context_partition,
            qc,
        ) = formalize_tables(
            primary_contexts,
            hla_i + hla_ii,
            excluded_i + excluded_ii,
            lookup,
        )
        event_peptide_master = ANALYSIS.build_event_peptide_master(occurrences)

        for path, rows, columns in (
            (outputs["peptide_master"], peptide_master, PEPTIDE_COLUMNS),
            (outputs["peptide_occurrence"], occurrences, OCCURRENCE_COLUMNS),
            (
                outputs["peptide_exclusion_audit"],
                exclusions,
                EXCLUSION_COLUMNS,
            ),
            (outputs["s3_qc"], qc, QC_COLUMNS),
            (
                outputs["context_partition_audit"],
                context_partition,
                CONTEXT_PARTITION_COLUMNS,
            ),
            (
                outputs["event_peptide_master"],
                event_peptide_master,
                EVENT_PEPTIDE_COLUMNS,
            ),
        ):
            OUTPUT.write_tsv_atomic(path, rows, columns)

        passes = Counter(row["source_id"] for row in occurrences)
        fails = Counter(row["source_id"] for row in exclusions)
        input_counts = Counter(row["source_id"] for row in contexts)
        counts_by_source = {
            source_id: {
                "n_input_contexts": input_counts[source_id],
                "n_peptide_occurrences": passes[source_id],
                "n_excluded_windows": fails[source_id],
            }
            for source_id in SOURCE_IDS
        }
        OUTPUT.write_stage_evidence(
            project_root=project_root,
            stage_root=stage_root,
            run_id=run_id,
            started_at_epoch=started_at_epoch,
            input_paths=inputs,
            input_row_counts={"s2_sequence_context_master": len(contexts)},
            output_paths=outputs,
            output_row_counts={
                "peptide_master": len(peptide_master),
                "peptide_occurrence": len(occurrences),
                "peptide_exclusion_audit": len(exclusions),
                "s3_qc": len(qc),
                "context_partition_audit": len(context_partition),
                "event_peptide_master": len(event_peptide_master),
            },
            counts_by_source=counts_by_source,
        )
        failed_checks = [row for row in qc if row["status"] != "pass"]
        if failed_checks:
            failed_ids = ";".join(f"{row['source_id']}:{row['check_id']}" for row in failed_checks)
            raise ValueError(f"Blocking S3 QC failed: {failed_ids}")
        OUTPUT.complete_stage(stage_root, run_id)
    except BaseException as error:
        OUTPUT.fail_stage(stage_root, state, error)
        raise
    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
