#!/usr/bin/env python3
# Biological logic | SNVs and indels | S4 Reference and risk assessment
# Screen S3 sequences against canonical and additional UniProt proteins, then screen the retained
# set against GENCODE translations.
# Keep exact-match evidence and the surviving source associations.
# The workflow exports only included HLA-I sequences for the subsequent prediction step.

"""Run self-contained SNV/INDEL S4 exact-AA self-risk annotation."""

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
STAGE_ID = "S4"
SOURCE_IDS = ("SNV", "INDEL")
S3_ROOT_REL = Path("02_publication_mainline/01_SNV_INDEL/02_output/03_peptide")
OUTPUT_ROOT_REL = Path("02_publication_mainline/01_SNV_INDEL/02_output/04_risk_annotation")
HUMAN_PROTEOME_FASTA_PATHS = (
    Path("/opt/gcneo/data/refdata/Uniprot/UP000005640_9606.fasta"),
    Path("/opt/gcneo/data/refdata/Uniprot/UP000005640_9606_additional.fasta.gz"),
)
PROJECT_ROOT_ENV = "SNV_INDEL_PROJECT_ROOT"
S3_ROOT_ENV = "SNV_INDEL_S3_OUTPUT_ROOT"
S4_ROOT_ENV = "SNV_INDEL_S4_OUTPUT_ROOT"
PROTEOME_ENV_NAMES = (
    "SNV_INDEL_UNIPROT_PRIMARY_FASTA",
    "SNV_INDEL_UNIPROT_ADDITIONAL_FASTA",
)
GENCODE_TRANSLATION_FASTA = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.pc_translations.fa"
)
GENCODE_TRANSLATION_ENV = "SNV_INDEL_GENCODE_TRANSLATION_FASTA"
# =============================================================================


SCRIPT_ROOT = Path(__file__).resolve().parent
DEFAULT_PROJECT_ROOT = SCRIPT_ROOT.parents[3]


def load_local_module(filename: str, module_name: str):
    """Load one numbered component from this directory only."""
    path = (SCRIPT_ROOT / filename).resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Missing SNV/INDEL S4 component: {path}")
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load SNV/INDEL S4 component: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    if Path(module.__file__).resolve() != path:
        raise ImportError(f"Loaded unexpected SNV/INDEL S4 module: {filename}")
    return module


INPUT = load_local_module("01_input_data.py", "snv_indel_s4_input_data")
SCREEN = load_local_module("02_exact_match_screen.py", "snv_indel_s4_exact_match_screen")
ANALYSIS = load_local_module("03_risk_analysis.py", "snv_indel_s4_risk_analysis")
OUTPUT = load_local_module("04_stage_output.py", "snv_indel_s4_stage_output")

# Stable local APIs used by source-scoped biological regression tests.
screen_peptides_against_proteome = SCREEN.screen_peptides_against_proteome
RISK_COLUMNS = ANALYSIS.RISK_COLUMNS
MEMBERSHIP_COLUMNS = ANALYSIS.MEMBERSHIP_COLUMNS
QC_COLUMNS = ANALYSIS.QC_COLUMNS


def build_tables(
    occurrences: list[dict[str, str]],
    matches: dict[str, object],
    reference_paths: tuple[Path, ...] | list[Path] | None = None,
):
    """Build S4 tables while retaining the established test-facing API."""
    if reference_paths is None:
        reference_paths = HUMAN_PROTEOME_FASTA_PATHS
    return ANALYSIS.build_tables(occurrences, matches, reference_paths)


def stage_paths(project_root: Path) -> tuple[Path, dict[str, Path], dict[str, Path]]:
    """Resolve formal data paths without depending on the current directory."""
    s3_root = Path(os.environ.get(S3_ROOT_ENV, str(project_root / S3_ROOT_REL))).resolve()
    stage_root = Path(os.environ.get(S4_ROOT_ENV, str(project_root / OUTPUT_ROOT_REL))).resolve()
    proteomes = tuple(
        Path(os.environ.get(env_name, str(default))).resolve()
        for env_name, default in zip(PROTEOME_ENV_NAMES, HUMAN_PROTEOME_FASTA_PATHS)
    )
    inputs = {
        "s3_peptide_occurrence": s3_root / "02_peptide_occurrence.tsv",
        "s3_done": s3_root / ".done",
        "human_proteome_fasta_1": proteomes[0],
        "human_proteome_fasta_2": proteomes[1],
        "gencode_ALL_translation_fasta": Path(
            os.environ.get(GENCODE_TRANSLATION_ENV, str(GENCODE_TRANSLATION_FASTA))
        ).resolve(),
    }
    outputs = {
        "risk_annotation": stage_root / "01_risk_annotation.tsv",
        "candidate_membership": stage_root / "02_candidate_membership.tsv",
        "s4_qc": stage_root / "03_qc.tsv",
    }
    return s3_root, inputs, outputs


def main() -> int:
    """Execute S4 in one command from 02_project or this code directory."""
    project_root = Path(os.environ.get(PROJECT_ROOT_ENV, str(DEFAULT_PROJECT_ROOT))).resolve()
    s3_root, inputs, outputs = stage_paths(project_root)
    stage_root = Path(os.environ.get(S4_ROOT_ENV, str(project_root / OUTPUT_ROOT_REL))).resolve()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_snv_indel_{os.getpid()}"
    started_at_epoch = time.time()
    state = OUTPUT.start_stage(stage_root, run_id)
    try:
        occurrences, proteome_paths = INPUT.load_inputs(
            s3_root,
            inputs["s3_peptide_occurrence"],
            (inputs["human_proteome_fasta_1"], inputs["human_proteome_fasta_2"]),
        )
        matches = SCREEN.screen_peptides_against_proteome(
            {row["peptide_sequence"] for row in occurrences},
            proteome_paths,
        )
        risks, membership, qc = ANALYSIS.build_tables(
            occurrences,
            matches,
            proteome_paths,
        )
        gencode_path = inputs["gencode_ALL_translation_fasta"]
        if not gencode_path.is_file():
            raise FileNotFoundError(gencode_path)
        reached = {
            row["peptide_sequence"] for row in membership if row["candidate_status"] == "included"
        }
        gencode_stats = {}
        gencode_matches = SCREEN.screen_peptides_against_proteome(
            reached, (gencode_path,), reference_format="gencode", statistics=gencode_stats
        )
        ANALYSIS.apply_gencode_filter(
            occurrences,
            risks,
            membership,
            qc,
            gencode_matches,
            gencode_path,
            gencode_stats["n_reference_records_scanned"],
        )
        OUTPUT.write_tsv_atomic(outputs["risk_annotation"], risks, RISK_COLUMNS)
        OUTPUT.write_tsv_atomic(outputs["candidate_membership"], membership, MEMBERSHIP_COLUMNS)
        OUTPUT.write_tsv_atomic(outputs["s4_qc"], qc, QC_COLUMNS)

        included = Counter(
            row["source_id"] for row in membership if row["candidate_status"] == "included"
        )
        excluded = Counter(
            row["source_id"] for row in membership if row["candidate_status"] == "excluded"
        )
        input_counts = Counter(row["source_id"] for row in occurrences)
        counts_by_source = {
            source_id: {
                "n_input_occurrences": input_counts[source_id],
                "n_included_candidates": included[source_id],
                "n_excluded_candidates": excluded[source_id],
            }
            for source_id in SOURCE_IDS
        }
        OUTPUT.write_stage_evidence(
            project_root=project_root,
            stage_root=stage_root,
            run_id=run_id,
            started_at_epoch=started_at_epoch,
            input_paths=inputs,
            input_row_counts={"s3_peptide_occurrence": len(occurrences)},
            output_paths=outputs,
            output_row_counts={
                "risk_annotation": len(risks),
                "candidate_membership": len(membership),
                "s4_qc": len(qc),
            },
            counts_by_source=counts_by_source,
        )
        OUTPUT.complete_stage(stage_root, run_id)
    except BaseException as error:
        OUTPUT.fail_stage(stage_root, state, error)
        raise
    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
