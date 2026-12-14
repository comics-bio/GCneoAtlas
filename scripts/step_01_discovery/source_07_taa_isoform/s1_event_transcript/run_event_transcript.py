#!/usr/bin/env python3
# Biological logic | Tumor-associated isoforms | S1 Event and transcript interpretation
# Interpret only S0-admitted transcript events in GENCODE v49.
# Assign the exact measured ENST as the source, enumerate coding comparators within its gene and
# report localization separately.
# The number of comparator rows must not alter the patient denominator.

"""Interpret admitted TAA transcript events against exact GENCODE v49 metadata."""

from __future__ import annotations
import sys
import importlib.util
from pathlib import Path


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "TAA_S1_event_transcript"
REFERENCE_ANNOTATION_VERSION = "GENCODE_v49"

MASTER_COLUMNS = (
    "source_id",
    "event_id",
    "event_key_version",
    "transcript_id",
    "transcript_id_base",
    "transcript_symbol",
    "gene_id",
    "gene_symbol",
    "protein_id",
    "strand",
    "transcript_selection",
    "reference_annotation_version",
)
AUDIT_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_source",
    "transcript_id",
    "transcript_selection",
    "qc_status",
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
OUTPUT_KEY_FIELDS = {
    "event_transcript_master": ("source_id", "event_id", "transcript_id"),
    "transcript_selection_audit": (
        "source_id",
        "event_id",
        "transcript_id_source",
        "transcript_id",
        "transcript_selection",
    ),
    "event_subcellular_location": (
        "source_id",
        "event_id",
        "gene_symbol",
        "uniprot_accession",
        "localization_term",
        "annotation_source",
        "annotation_version",
    ),
    "s1_qc": ("source_id", "stage_id", "check_id"),
}
# =============================================================================


STAGE_CODE_ROOT = Path(__file__).resolve().parent


def _load_local(filename: str, module_name: str):
    path = STAGE_CODE_ROOT / filename
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load TAA S1 component: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


_io = _load_local("01_stage_io.py", "taa_s1_stage_io")
_admission = _load_local("02_input_admission.py", "taa_s1_input_admission")
_gencode = _load_local("03_gencode.py", "taa_s1_gencode_runtime")
_selection = _load_local("04_transcript_selection.py", "taa_s1_transcript_selection_runtime")
_stage_output = _load_local("05_stage_output.py", "taa_s1_stage_output")
_localization = _load_local("06_subcellular_location.py", "taa_s1_subcellular_location_runtime")

PROJECT_ROOT = _io.locate_project_root(Path(__file__))


def main() -> int:
    """Admit S0, select transcript relations, run QC, and publish S1."""
    mainline = _io.mainline_root(PROJECT_ROOT)
    outputs = _io.output_paths(PROJECT_ROOT)
    stage_root = outputs["event_transcript_master"].parent
    with _stage_output.stage_run(stage_root, STAGE_ID) as state:
        return _run_stage(mainline, stage_root, outputs, state)


def _run_stage(
    mainline: Path,
    stage_root: Path,
    outputs: dict[str, Path],
    state: dict[str, object],
) -> int:
    upstream = mainline / "02_output" / "00_event_frequency"
    _admission.require_completed_stage(PROJECT_ROOT, upstream)
    membership_path = upstream / "02_event_membership.tsv"
    membership = _io.read_tsv(membership_path)
    admitted = _admission.admitted_membership(membership)

    gencode_gtf = _admission.resolve_gencode_gtf()
    localization_path = _admission.resolve_subcellular_location()
    transcript_registry = _gencode.load_transcript_metadata(gencode_gtf)
    transcript_ids = [row["transcript_id"] for row in admitted]
    master, audit = _selection.select_event_transcripts(transcript_ids, transcript_registry)
    localization_rows = _io.read_tsv(localization_path)
    event_locations = _localization.build_event_locations(master, localization_rows)

    admitted_events = {row["event_id"] for row in admitted}
    admitted_event_by_transcript = {row["transcript_id"]: row["event_id"] for row in admitted}
    source_rows = [row for row in master if row["transcript_selection"] == "source_transcript"]
    resolved_events = {row["event_id"] for row in source_rows}
    resolved_relations = {(row["event_id"], row["transcript_id"]) for row in source_rows}
    failed_source_ids = {
        row["transcript_id_source"]
        for row in audit
        if row["transcript_id"] == "not_applicable"
        or row["transcript_selection"] == "source_transcript"
    }
    failed_events = {
        admitted_event_by_transcript[transcript_id]
        for transcript_id in failed_source_ids
        if transcript_id in admitted_event_by_transcript
    }

    if len(admitted) != len(resolved_events) + len(failed_events):
        raise ValueError("TAA S1 input partition is incomplete")
    if resolved_events | failed_events != admitted_events:
        raise ValueError("TAA S1 changed one or more admitted event identities")
    expected_resolved_relations = {
        (admitted_event_by_transcript[transcript_id], transcript_id)
        for transcript_id in transcript_ids
        if transcript_id not in failed_source_ids
    }
    if resolved_relations != expected_resolved_relations:
        raise ValueError(
            "TAA S1 source event-transcript relation differs from admitted S0 identity"
        )

    source_relation_mismatches = len(source_rows) - len(resolved_relations)
    location_events = {row["event_id"] for row in event_locations}
    annotated_location_events = {
        row["event_id"]
        for row in event_locations
        if row["subcellular_location_status"] == "annotated"
    }
    if location_events != resolved_events:
        raise ValueError("TAA S1 localization sidecar does not cover every resolved source event")
    qc_observations = (
        (
            "s0_event_partition",
            len(admitted),
            len(resolved_events) + len(failed_events),
            "blocking",
        ),
        (
            "event_id_is_transcript_symbol",
            sum(row["event_id"] != row["transcript_symbol"] for row in source_rows),
            0,
            "blocking",
        ),
        (
            "versioned_enst_separate",
            sum(row["event_id"] == row["transcript_id"] for row in master),
            0,
            "blocking",
        ),
        ("source_relation_uniqueness", source_relation_mismatches, 0, "blocking"),
        (
            "subcellular_location_event_complete",
            len(location_events),
            len(resolved_events),
            "blocking",
        ),
        (
            "subcellular_location_gene_coverage",
            len(annotated_location_events),
            len(resolved_events),
            "informational",
        ),
    )
    qc = [
        {
            "source_id": "TAA",
            "stage_id": "S1",
            "check_id": check_id,
            "qc_status": (
                "pass"
                if observed == expected
                else "warning"
                if severity == "informational"
                else "fail"
            ),
            "observed": observed,
            "expected": expected,
        }
        for check_id, observed, expected, severity in qc_observations
    ]
    if any(row["qc_status"] == "fail" for row in qc):
        raise ValueError(f"TAA S1 blocking QC failed: {qc}")

    for artifact_id, rows, columns in (
        (
            "event_transcript_master",
            master,
            MASTER_COLUMNS,
        ),
        (
            "transcript_selection_audit",
            audit,
            AUDIT_COLUMNS,
        ),
        (
            "event_subcellular_location",
            event_locations,
            _localization.LOCATION_COLUMNS,
        ),
        ("s1_qc", qc, QC_COLUMNS),
    ):
        _io.validate_table(
            rows,
            columns,
            OUTPUT_KEY_FIELDS[artifact_id],
            label=artifact_id,
        )
        _io.write_tsv_atomic(outputs[artifact_id], rows, columns)

    counts = {
        "n_input": len(admitted),
        "n_pass": len(resolved_events),
        "n_fail": len(failed_events),
        "n_unique_events": len(resolved_events),
        "n_unique_contexts": 0,
        "n_unique_peptides": 0,
    }
    _stage_output.complete_stage_without_hashes(
        project_root=PROJECT_ROOT,
        stage_code_root=STAGE_CODE_ROOT,
        stage_root=stage_root,
        state=state,
        outputs=outputs,
        inputs={
            "s0_event_membership": membership_path,
            "s0_done": upstream / ".done",
            "gencode_gtf": gencode_gtf,
            "subcellular_location_annotation": localization_path,
        },
        parameters={
            "reference_annotation_version": REFERENCE_ANNOTATION_VERSION,
            "localization_annotation_scope": "reviewed_gene_level",
            "localization_evidence_boundary": (
                "manual_review_metadata_only_not_selected_isoform_surface_"
                "accessibility_HLA_presentation_or_immunogenicity_evidence"
            ),
        },
        counts=counts,
        output_row_counts={
            "event_transcript_master": len(master),
            "transcript_selection_audit": len(audit),
            "event_subcellular_location": len(event_locations),
            "s1_qc": len(qc),
        },
    )
    print(
        f"TAA S1 complete: admitted_events={len(admitted)} "
        f"resolved_events={len(resolved_events)} master_relations={len(master)} "
        f"location_rows={len(event_locations)} audit_rows={len(audit)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
