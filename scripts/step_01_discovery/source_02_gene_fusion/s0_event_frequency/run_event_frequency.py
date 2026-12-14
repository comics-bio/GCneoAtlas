#!/usr/bin/env python3
# Biological logic | Gene fusions | S0 Event frequency
# Assemble eligible fusion carriers, then retain a directional event when its distinct patient
# frequency is at least 1%.
# Export the unfiltered frequency table, membership decisions and carrier links.
# The denominator includes eligible patients with no qualifying event.

"""Run Fusion S0 from caller records to patient-union event frequency."""

from __future__ import annotations

from pathlib import Path
import json
import importlib
import os
import sys
import time
from datetime import datetime, timezone


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S0"
SHARED_PUBLIC_THRESHOLD = 0.01
OUTPUT_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/00_event_frequency")


SCRIPT_ROOT = Path(__file__).resolve().parents[1]
STAGE_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_ROOT.parents[2]
for path in (STAGE_ROOT, SCRIPT_ROOT):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from contracts import ContractRegistry  # noqa: E402
from evidence import write_stage_evidence  # noqa: E402
from manifests import sha256_file  # noqa: E402
from stage_state import StageRunState  # noqa: E402
from tabular import write_tsv_atomic  # noqa: E402

PREPARE = importlib.import_module("02_prepare_event_carriers")
CALCULATE = importlib.import_module("03_calculate_event_frequency")
CARRIER_COLUMNS = CALCULATE.CARRIER_COLUMNS
EXCLUSION_COLUMNS = CALCULATE.EXCLUSION_COLUMNS
FREQUENCY_COLUMNS = CALCULATE.FREQUENCY_COLUMNS
MEMBERSHIP_COLUMNS = CALCULATE.MEMBERSHIP_COLUMNS
QC_COLUMNS = CALCULATE.QC_COLUMNS
calculate_frequency_tables = CALCULATE.calculate_frequency_tables
prepare_event_carriers = PREPARE.prepare_event_carriers


def normalized_transcript(value: object, partner_symbol: object = "") -> str:
    """Compatibility export for the reviewed intergenic transcript rule."""
    return PREPARE.normalized_transcript(value, partner_symbol)


def build_tables() -> tuple[dict[str, list[dict[str, object]]], dict[str, Path], int]:
    """Prepare carriers, then calculate event frequency and shared membership."""
    carrier_rows, exclusions, eligible_patients, input_paths, n_input = prepare_event_carriers()
    tables = calculate_frequency_tables(
        carrier_rows=carrier_rows,
        exclusions=exclusions,
        eligible_patients=eligible_patients,
        n_input=n_input,
        shared_public_threshold=SHARED_PUBLIC_THRESHOLD,
        stage_id=STAGE_ID,
    )
    return tables, input_paths, n_input


def output_paths() -> dict[str, Path]:
    """Return the unchanged five-table S0 output contract."""
    root = PROJECT_ROOT / OUTPUT_ROOT_REL
    return {
        "event_frequency_master": root / "01_event_frequency_master.tsv",
        "event_membership": root / "02_event_membership.tsv",
        "s0_exclusion_audit": root / "03_exclusion_audit.tsv",
        "s0_qc": root / "04_qc.tsv",
        "event_carrier_map": root / "05_event_carrier_map.tsv",
    }


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + (f"_fusion_{os.getpid()}")
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    outputs = output_paths()
    with StageRunState(stage_root, run_id, STAGE_ID) as state:
        tables, inputs, n_input = build_tables()
        registry = ContractRegistry(PROJECT_ROOT)
        contracts = {
            "event_frequency_master": "common_event_frequency",
            "event_membership": "common_event_membership",
            "s0_exclusion_audit": "common_s0_exclusion",
            "s0_qc": "common_s0_qc",
            "event_carrier_map": "fusion_event_carrier_map",
        }
        columns = {
            "event_frequency_master": FREQUENCY_COLUMNS,
            "event_membership": MEMBERSHIP_COLUMNS,
            "s0_exclusion_audit": EXCLUSION_COLUMNS,
            "s0_qc": QC_COLUMNS,
            "event_carrier_map": CARRIER_COLUMNS,
        }
        for artifact_id, contract_id in contracts.items():
            registry.validate_declared_columns(list(columns[artifact_id]), label=artifact_id)
            registry.validate_rows(contract_id, tables[artifact_id])
            write_tsv_atomic(outputs[artifact_id], tables[artifact_id], columns[artifact_id])

        write_stage_evidence(
            project_root=PROJECT_ROOT,
            stage_root=stage_root,
            run_id=run_id,
            stage_id=STAGE_ID,
            started_at_epoch=started,
            input_paths=inputs,
            output_paths=outputs,
            counts_by_source={
                "Fusion": {
                    "n_input": n_input,
                    "n_output_events": len(tables["event_frequency_master"]),
                    "n_output_carriers": len(tables["event_carrier_map"]),
                    "n_fail": len(tables["s0_exclusion_audit"]),
                }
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
                    (1, "canonical_caller_records", n_input),
                    (
                        2,
                        "formal_event_carrier_relations",
                        len(tables["event_carrier_map"]),
                    ),
                    (
                        3,
                        "directional_exact_breakpoint_events",
                        len(tables["event_frequency_master"]),
                    ),
                    (
                        4,
                        "shared_public_events",
                        sum(
                            row["frequency_gate_status"] == "included"
                            for row in tables["event_membership"]
                        ),
                    ),
                )
            ],
            warnings=[],
        )
        if any(row["status"] == "fail" for row in tables["s0_qc"]):
            raise RuntimeError("Fusion S0 blocking QC failed")
        state.complete(
            {
                "input_manifest_sha256": sha256_file(stage_root / "logs" / "04_input_manifest.tsv"),
                "output_manifest_sha256": sha256_file(
                    stage_root / "logs" / "05_output_manifest.tsv"
                ),
                "blocking_qc_status": "pass",
            }
        )
    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
