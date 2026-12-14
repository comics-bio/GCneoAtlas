#!/usr/bin/env python3
# Biological logic | Tumor-associated isoforms | S2 Sequence reconstruction
# Require every source transcript to appear exactly once in the accepted-context or
# reconstruction-exclusion partition.
# Exclude partial CDS models before peptide generation.
# Retain the same-gene comparison contexts separately for the subsequent specificity assessment.

"""Build exact versioned TAA CDS/protein sequence contexts."""

from __future__ import annotations
import importlib.util
import sys
from pathlib import Path


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "TAA_S2_sequence_context"
REFERENCE_ANNOTATION_VERSION = "GENCODE_v49"
CONTEXT_TYPE = "taa_transcript_isoform"
TRANSLATION_POLICY = (
    "exact_gtf_genome_transcript_cds_protein_roundtrip_with_gencode_non_atg_and_mitochondrial_rules"
)
PARTIAL_CDS_POLICY = "exclude_before_peptide_generation"

CONTEXT_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "transcript_symbol",
    "gene_id",
    "gene_symbol",
    "protein_id",
    "chromosome",
    "strand",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "isoform_cds_nt",
    "isoform_protein_sequence",
    "cds_length_nt",
    "cds_segment_count",
    "gtf_tags",
    "partial_cds_flags",
    "cds_completeness_status",
    "gtf_cds_intervals_1based_closed",
    "genome_fetch_intervals_0based_half_open",
    "gtf_phase_audit",
    "coordinate_rule",
    "coordinate_system",
    "transcript_round_trip_status",
    "cds_round_trip_status",
    "transcript_selection",
    "sequence_reconstruction_status",
    "reference_annotation_version",
    "sequence_sha256",
)
EXCLUSION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "projection_model",
    "gtf_tags",
    "partial_cds_flags",
    "cds_completeness_status",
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
        raise ImportError(f"Cannot load TAA S2 component: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


_io = _load_local("01_stage_io.py", "taa_s2_stage_io")
_admission = _load_local("02_input_admission.py", "taa_s2_input_admission")
_gencode = _load_local("03_gencode.py", "taa_s2_gencode_runtime")
_reconstruction = _load_local("04_context_reconstruction.py", "taa_s2_context_reconstruction")
_stage_output = _load_local("05_stage_output.py", "taa_s2_stage_output")

ContractRegistry = _io.ContractRegistry
PROJECT_ROOT = _io.locate_project_root(Path(__file__))


def source_context_partition(
    event_transcripts: list[dict[str, object]],
    context_rows: list[dict[str, object]],
    exclusions: list[dict[str, object]],
) -> dict[str, int]:
    """Audit source relations at event plus transcript grain."""
    source_input_rows = [
        row for row in event_transcripts if row["transcript_selection"] == "source_transcript"
    ]
    source_input_keys = {
        (str(row["event_id"]), str(row["transcript_id"])) for row in source_input_rows
    }
    source_context_keys = {
        (str(row["event_id"]), str(row["transcript_id"]))
        for row in context_rows
        if row["transcript_selection"] == "source_transcript"
    }
    source_exclusion_keys = {
        (str(row["event_id"]), str(row["transcript_id"]))
        for row in exclusions
        if (str(row["event_id"]), str(row["transcript_id"])) in source_input_keys
    }
    covered_keys = source_context_keys | source_exclusion_keys
    mismatch_count = (
        len(source_input_keys.symmetric_difference(covered_keys))
        + len(source_context_keys & source_exclusion_keys)
        + len(source_input_rows)
        - len(source_input_keys)
    )
    return {
        "n_input": len(source_input_rows),
        "n_covered": len(covered_keys),
        "n_key_mismatches": mismatch_count,
    }


def main() -> int:
    """Admit S1, reconstruct exact contexts, run QC, and publish S2."""
    mainline = _io.mainline_root(PROJECT_ROOT)
    outputs = _io.output_paths(PROJECT_ROOT)
    stage_root = outputs["sequence_context_master"].parent
    with _stage_output.stage_run(stage_root, STAGE_ID) as state:
        return _run_stage(mainline, stage_root, outputs, state)


def _run_stage(
    mainline: Path,
    stage_root: Path,
    outputs: dict[str, Path],
    state: dict[str, object],
) -> int:
    upstream = mainline / "02_output" / "01_event_transcript"
    _admission.require_completed_stage(PROJECT_ROOT, upstream)
    event_transcript_path = upstream / "01_event_transcript_master.tsv"
    event_transcripts = _io.read_tsv(event_transcript_path)
    contracts = ContractRegistry(PROJECT_ROOT)
    contracts.validate_rows("event_transcript_master", event_transcripts)

    resources = _admission.resolve_gencode_resources(PROJECT_ROOT)
    registry = _gencode.load_transcript_metadata(resources["gencode_v49_gtf"])
    _admission.validate_event_transcript_rows(event_transcripts, registry)

    contexts, exclusions = _reconstruction.build_isoform_contexts(
        event_transcripts,
        registry,
        resources["gencode_v49_transcript_fasta"],
        resources["gencode_v49_cds_fasta"],
        resources["gencode_v49_protein_fasta"],
        resources["gencode_v49_genome_fasta"],
    )
    rows = [_reconstruction.context_to_row(context) for context in contexts]
    if len(event_transcripts) != len(rows) + len(exclusions):
        raise ValueError("TAA S2 input partition is incomplete")
    source_events = {
        row["event_id"] for row in rows if row["transcript_selection"] == "source_transcript"
    }
    if not source_events:
        raise ValueError("TAA S2 produced no validated source-isoform context")

    source_partition = source_context_partition(event_transcripts, rows, exclusions)
    qc_observations = (
        ("input_partition", len(event_transcripts), len(rows) + len(exclusions)),
        (
            "source_context_partition",
            source_partition["n_input"],
            source_partition["n_covered"],
        ),
        (
            "source_context_key_mismatch",
            source_partition["n_key_mismatches"],
            0,
        ),
        (
            "cds_protein_round_trip",
            sum(
                not str(row["sequence_reconstruction_status"]).startswith(("exact_", "gencode_"))
                for row in rows
            ),
            0,
        ),
        (
            "genome_transcript_cds_round_trip",
            sum(
                row["transcript_round_trip_status"] != "exact_cds_within_same_version_transcript"
                or row["cds_round_trip_status"]
                != "exact_genome_assembled_cds_matches_registered_cds"
                for row in rows
            ),
            0,
        ),
        (
            "partial_cds_excluded",
            sum(row["cds_completeness_status"] != "complete" for row in rows),
            0,
        ),
    )
    qc = [
        {
            "source_id": "TAA",
            "stage_id": "S2",
            "check_id": check_id,
            "qc_status": "pass" if observed == expected else "fail",
            "observed": observed,
            "expected": expected,
        }
        for check_id, observed, expected in qc_observations
    ]
    if any(row["qc_status"] != "pass" for row in qc):
        raise ValueError(f"TAA S2 blocking QC failed: {qc}")

    _io.validate_output_contract_paths(PROJECT_ROOT, outputs, contracts)
    for contract_id, contract_rows, columns in (
        ("sequence_context_master", rows, CONTEXT_COLUMNS),
        ("sequence_exclusion_audit", exclusions, EXCLUSION_COLUMNS),
        ("s2_qc", qc, QC_COLUMNS),
    ):
        contracts.validate_rows(contract_id, contract_rows)
        contracts.validate_declared_columns(columns, label=f"TAA {contract_id}")
        _io.write_tsv_atomic(outputs[contract_id], contract_rows, columns)

    counts = {
        "n_input": len(event_transcripts),
        "n_pass": len(rows),
        "n_fail": len(exclusions),
        "n_unique_events": len(source_events),
        "n_unique_contexts": len(rows),
        "n_unique_peptides": 0,
    }
    completion_inputs = {
        "s1_event_transcript_master": event_transcript_path,
        "s1_done": upstream / ".done",
        **resources,
    }
    _stage_output.complete_stage_without_hashes(
        project_root=PROJECT_ROOT,
        stage_code_root=STAGE_CODE_ROOT,
        stage_root=stage_root,
        state=state,
        outputs=outputs,
        inputs=completion_inputs,
        parameters={
            "reference_annotation_version": REFERENCE_ANNOTATION_VERSION,
            "context_type": CONTEXT_TYPE,
            "translation_policy": TRANSLATION_POLICY,
            "partial_cds_policy": PARTIAL_CDS_POLICY,
        },
        counts=counts,
        output_row_counts={
            "sequence_context_master": len(rows),
            "sequence_exclusion_audit": len(exclusions),
            "s2_qc": len(qc),
        },
    )
    print(
        f"TAA S2 complete: input_relations={len(event_transcripts)} "
        f"contexts={len(rows)} exclusions={len(exclusions)} "
        f"source_events={len(source_events)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
