#!/usr/bin/env python3
# Biological logic | Tumor-associated isoforms | S3 Peptide generation
# Generate native HLA-I peptide windows for the admitted source isoforms.
# Reconcile the peptide master with the full occurrence and source-context tables.
# Isoform specificity is evaluated downstream and is not implied by the generation of a sequence.

"""Generate native-isoform TAA HLA-I peptide entities and occurrences."""

from __future__ import annotations
import importlib.util
import sys
from pathlib import Path


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "TAA_S3_peptide"
HLA_I_PEPTIDE_LENGTHS = (8, 9, 10, 11)
CANDIDATE_TYPE = "non_mutant_taa_isoform"
REFERENCE_ANNOTATION_VERSION = "GENCODE_v49"

PEPTIDE_MASTER_COLUMNS = (
    "source_id",
    "peptide_sequence",
    "peptide_length",
    "mhc_class",
    "evidence_boundary",
)
PEPTIDE_OCCURRENCE_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "peptide_sequence",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "peptide_coding_nt",
    "gene_id",
    "gene_symbol",
    "transcript_symbol",
    "evidence_boundary",
)
PEPTIDE_EXCLUSION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "mhc_class",
    "failed_step",
    "qc_reason",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "qc_status",
    "observed",
    "expected",
)
# =============================================================================


STAGE_CODE_ROOT = Path(__file__).resolve().parent


def _load_local(filename: str, module_name: str):
    path = STAGE_CODE_ROOT / filename
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load TAA S3 component: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


_io = _load_local("01_stage_io.py", "taa_s3_stage_io")
_admission = _load_local("02_input_admission.py", "taa_s3_input_admission")
_generation = _load_local("03_peptide_generation.py", "taa_s3_peptide_generation")
_tables = _load_local("04_peptide_tables.py", "taa_s3_peptide_tables")
_stage_output = _load_local("05_stage_output.py", "taa_s3_stage_output")

ContractRegistry = _io.ContractRegistry
PROJECT_ROOT = _io.locate_project_root(Path(__file__))


def main() -> int:
    """Admit S2, generate 8-11mers, run QC, and publish S3."""
    mainline = _io.mainline_root(PROJECT_ROOT)
    outputs = _io.output_paths(PROJECT_ROOT)
    stage_root = outputs["peptide_master"].parent
    with _stage_output.stage_run(stage_root, STAGE_ID) as state:
        return _run_stage(mainline, stage_root, outputs, state)


def _run_stage(
    mainline: Path,
    stage_root: Path,
    outputs: dict[str, Path],
    state: dict[str, object],
) -> int:
    upstream = mainline / "02_output" / "02_sequence_context"
    _admission.require_completed_stage(PROJECT_ROOT, upstream)
    context_path = upstream / "01_sequence_context_master.tsv"
    context_rows = _io.read_tsv(context_path)
    _admission.validate_context_table_shape(context_rows)

    contracts = ContractRegistry(PROJECT_ROOT)
    contracts.validate_rows("sequence_context_master", context_rows)
    contexts = _generation.admit_contexts(context_rows)
    source_contexts = [
        context for context in contexts if context.transcript_role == "source_transcript"
    ]

    occurrences, exclusions = _generation.generate_peptide_occurrences(
        contexts, HLA_I_PEPTIDE_LENGTHS
    )
    peptide_master = _tables.build_peptide_master(occurrences)
    if not peptide_master:
        raise ValueError("TAA S3 produced no legal HLA-I peptides")

    partition = _tables.source_context_partition(contexts, occurrences, exclusions)
    if partition["n_key_mismatches"]:
        raise ValueError(f"TAA S3 source-context pass/fail lineage is not closed: {partition}")
    lineage = _tables.audit_occurrence_lineage(
        contexts,
        occurrences,
        peptide_master,
        HLA_I_PEPTIDE_LENGTHS,
        _generation.translate_cds,
    )
    if lineage["master_lineage_mismatches"]:
        raise ValueError(f"TAA S3 peptide master/occurrence lineage is not closed: {lineage}")

    qc_observations = (
        ("peptide_length", lineage["invalid_lengths"], 0),
        ("aa_nt_round_trip", lineage["aa_nt_mismatches"], 0),
        ("context_foreign_key", lineage["orphan_occurrences"], 0),
        (
            "source_context_partition",
            partition["n_input"],
            partition["n_covered"],
        ),
    )
    qc = [
        {
            "source_id": "TAA",
            "stage_id": "S3",
            "check_id": check_id,
            "qc_status": "pass" if observed == expected else "fail",
            "observed": observed,
            "expected": expected,
        }
        for check_id, observed, expected in qc_observations
    ]
    if any(row["qc_status"] != "pass" for row in qc):
        raise ValueError(f"TAA S3 blocking QC failed: {qc}")

    _io.validate_output_contract_paths(PROJECT_ROOT, outputs, contracts)
    for contract_id, rows, columns in (
        ("peptide_master", peptide_master, PEPTIDE_MASTER_COLUMNS),
        (
            "peptide_occurrence",
            occurrences,
            PEPTIDE_OCCURRENCE_COLUMNS,
        ),
        (
            "peptide_exclusion_audit",
            exclusions,
            PEPTIDE_EXCLUSION_COLUMNS,
        ),
        ("s3_qc", qc, QC_COLUMNS),
    ):
        contracts.validate_rows(contract_id, rows)
        contracts.validate_declared_columns(columns, label=f"TAA {contract_id}")
        _io.write_tsv_atomic(outputs[contract_id], rows, columns)

    passed_source_keys = {(str(row["event_id"]), str(row["transcript_id"])) for row in occurrences}
    counts = {
        "n_input": len(source_contexts),
        "n_pass": len(passed_source_keys),
        "n_fail": len(exclusions),
        "n_unique_events": len({str(row["event_id"]) for row in occurrences}),
        "n_unique_contexts": len(passed_source_keys),
        "n_unique_peptides": len(peptide_master),
    }
    _stage_output.complete_stage_without_hashes(
        project_root=PROJECT_ROOT,
        stage_code_root=STAGE_CODE_ROOT,
        stage_root=stage_root,
        state=state,
        outputs=outputs,
        inputs={
            "s2_sequence_context_master": context_path,
            "s2_done": upstream / ".done",
        },
        parameters={
            "hla_class": "HLA-I",
            "peptide_lengths": HLA_I_PEPTIDE_LENGTHS,
            "candidate_type": CANDIDATE_TYPE,
            "reference_annotation_version": REFERENCE_ANNOTATION_VERSION,
        },
        counts=counts,
        output_row_counts={
            "peptide_master": len(peptide_master),
            "peptide_occurrence": len(occurrences),
            "peptide_exclusion_audit": len(exclusions),
            "s3_qc": len(qc),
        },
    )
    print(
        f"TAA S3 complete: source_contexts={len(source_contexts)} "
        f"occurrences={len(occurrences)} unique_peptides={len(peptide_master)} "
        f"exclusions={len(exclusions)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
