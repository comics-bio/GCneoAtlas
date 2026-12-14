#!/usr/bin/env python3
# Biological logic | Gene fusions | S1 Event and transcript interpretation
# Restrict transcript interpretation to events passing the S0 patient-frequency gate.
# Resolve both caller partners together, retain the selection evidence and annotate each
# partner's localization.
# Only the accepted pairs provide the transcript relationships for S2.

"""Run Fusion S1 from shared events to paired caller transcripts."""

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
STAGE_ID = "S1"
S0_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/00_event_frequency")
OUTPUT_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/01_event_transcript")
# =============================================================================


STAGE_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = STAGE_ROOT.parents[3]
if str(STAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(STAGE_ROOT))

INPUT_DATA = importlib.import_module("01_input_data")
TRANSCRIPT_SELECTION = importlib.import_module("02_transcript_selection")
LOCALIZATION = importlib.import_module("03_localization_annotation")
STAGE_OUTPUT = importlib.import_module("04_stage_output")

EVENT_FIELDS = TRANSCRIPT_SELECTION.EVENT_FIELDS
MASTER_COLUMNS = TRANSCRIPT_SELECTION.MASTER_COLUMNS
AUDIT_COLUMNS = TRANSCRIPT_SELECTION.AUDIT_COLUMNS
LOCATION_COLUMNS = LOCALIZATION.LOCATION_COLUMNS
QC_COLUMNS = STAGE_OUTPUT.QC_COLUMNS

# Compatibility exports used by formal biological-boundary tests.
read_tsv = INPUT_DATA.read_tsv
resolve_transcript = TRANSCRIPT_SELECTION.resolve_transcript
resolve_partner_transcript = TRANSCRIPT_SELECTION.resolve_partner_transcript
source_record_partition_counts = TRANSCRIPT_SELECTION.source_record_partition_counts
write_tsv_atomic = STAGE_OUTPUT.write_tsv_atomic


def build_tables(
    carriers: list[dict[str, str]],
    membership: list[dict[str, str]],
    transcript_registry: dict,
    localization_rows: list[dict[str, str]],
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Build the unchanged four-table S1 analysis result."""
    master, audit = TRANSCRIPT_SELECTION.build_transcript_tables(
        carriers,
        membership,
        transcript_registry,
    )
    locations = LOCALIZATION.build_event_locations(membership, localization_rows)
    partition = source_record_partition_counts(carriers, membership, master)
    qc = STAGE_OUTPUT.build_qc(
        master,
        audit,
        locations,
        partition,
    )
    return master, audit, locations, qc


def input_paths() -> dict[str, Path]:
    """Resolve the unchanged S1 input artifact set."""
    s0_root = PROJECT_ROOT / S0_ROOT_REL
    return {
        "s0_event_membership": s0_root / "02_event_membership.tsv",
        "s0_event_carrier_map": s0_root / "05_event_carrier_map.tsv",
        "s0_done": s0_root / ".done",
        "gencode_gtf": INPUT_DATA.resolve_gencode_gtf(),
        "subcellular_location_annotation": INPUT_DATA.resolve_localization_file(),
    }


def output_paths() -> dict[str, Path]:
    """Return the unchanged four-table S1 output contract."""
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    return {
        "event_transcript_master": stage_root / "01_event_transcript_master.tsv",
        "transcript_selection_audit": stage_root / "02_transcript_selection_audit.tsv",
        "event_subcellular_location": stage_root / "03_event_subcellular_location.tsv",
        "s1_qc": stage_root / "04_qc.tsv",
    }


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + (f"_fusion_{os.getpid()}")
    s0_root = PROJECT_ROOT / S0_ROOT_REL
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    inputs = input_paths()
    outputs = output_paths()

    state = STAGE_OUTPUT.start_stage(stage_root, run_id)
    try:
        INPUT_DATA.validate_s0_completion(s0_root, PROJECT_ROOT)
        carriers = read_tsv(inputs["s0_event_carrier_map"])
        membership = read_tsv(inputs["s0_event_membership"])
        transcript_registry = INPUT_DATA.load_transcript_registry(inputs["gencode_gtf"])
        master, audit, locations, qc = build_tables(
            carriers,
            membership,
            transcript_registry,
            read_tsv(inputs["subcellular_location_annotation"]),
        )
        partition = source_record_partition_counts(carriers, membership, master)
        tables = {
            "event_transcript_master": master,
            "transcript_selection_audit": audit,
            "event_subcellular_location": locations,
            "s1_qc": qc,
        }
        columns = {
            "event_transcript_master": MASTER_COLUMNS,
            "transcript_selection_audit": AUDIT_COLUMNS,
            "event_subcellular_location": LOCATION_COLUMNS,
            "s1_qc": QC_COLUMNS,
        }
        STAGE_OUTPUT.validate_output_contracts(
            PROJECT_ROOT,
            tables,
            columns,
        )
        for artifact_id in (
            "event_transcript_master",
            "transcript_selection_audit",
            "event_subcellular_location",
            "s1_qc",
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
                "n_gated_out": partition["n_gated_out"],
                "n_output_transcript_pairs": len(master),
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
                    (2, "shared_gate_admitted_source_records", partition["n_input"]),
                    (
                        3,
                        "shared_gate_excluded_source_records",
                        partition["n_gated_out"],
                    ),
                    (4, "passed_source_records", partition["n_pass"]),
                    (5, "failed_source_records", partition["n_fail"]),
                    (6, "unique_paired_transcript_master_rows", len(master)),
                    (7, "transcript_admission_audit_rows", len(audit)),
                    (8, "partner_gene_localization_rows", len(locations)),
                )
            ],
            warnings=[
                {
                    "run_id": run_id,
                    "source_id": "Fusion",
                    "stage_id": STAGE_ID,
                    "step_id": "shared_event_gate",
                    "warning_code": "s0_nonshared_records_gated_out",
                    "warning_message": (
                        f"{partition['n_gated_out']} S0 source records are outside "
                        "the shared-event S1 admission grain and are reported "
                        "separately from S1 failures"
                    ),
                },
                {
                    "run_id": run_id,
                    "source_id": "Fusion",
                    "stage_id": STAGE_ID,
                    "step_id": "subcellular_location",
                    "warning_code": "gene_level_annotation_only",
                    "warning_message": (
                        "reviewed-human gene localization does not establish "
                        "fusion-protein localization or antigen presentation"
                    ),
                },
            ],
        )
        if any(row["status"] == "fail" for row in qc):
            raise RuntimeError("Fusion S1 blocking QC failed")
        STAGE_OUTPUT.complete_stage(
            state,
            {
                "output_manifest_sha256": STAGE_OUTPUT.file_content_sha256(
                    stage_root / "logs" / "05_output_manifest.tsv"
                ),
                "blocking_qc_status": "pass",
            },
        )
    except BaseException as error:
        STAGE_OUTPUT.fail_stage(state, error)
        raise
    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
