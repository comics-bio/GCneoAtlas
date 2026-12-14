#!/usr/bin/env python3
# Biological logic | SNVs and indels | S1 Event and transcript interpretation
# Resolve the transcript evidence for each eligible protein change by following S0
# event and variant keys.
# Preserve SNV and indel provenance through the selection audit and export the
# localization evidence separately.
# No peptide or HLA threshold applies here.

"""Run the self-contained SNV/INDEL S1 event-transcript analysis."""

from __future__ import annotations

import json
import os
import sys
import time
from datetime import datetime, timezone
from importlib import import_module
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S1"
LOCAL_COMPONENTS = (
    "01_input_data",
    "02_event_transcript_analysis",
    "03_stage_output",
)
# =============================================================================


SCRIPT_ROOT = Path(__file__).resolve().parent
if str(SCRIPT_ROOT) not in sys.path:
    sys.path.insert(0, str(SCRIPT_ROOT))

# Numeric component names are intentionally stage-local. Removing stale modules
# prevents collisions when several stage runners are loaded in one test process.
for component_name in LOCAL_COMPONENTS:
    sys.modules.pop(component_name, None)

INPUT_DATA = import_module("01_input_data")
ANALYSIS = import_module("02_event_transcript_analysis")
STAGE_OUTPUT = import_module("03_stage_output")

# Preserve the small import surface used by focused S1 tests and notebooks.
build_tables = ANALYSIS.build_tables
index_gene_localizations = INPUT_DATA.index_gene_localizations
MASTER_COLUMNS = ANALYSIS.MASTER_COLUMNS
AUDIT_COLUMNS = ANALYSIS.AUDIT_COLUMNS
LOCATION_COLUMNS = ANALYSIS.LOCATION_COLUMNS
QC_COLUMNS = ANALYSIS.QC_COLUMNS


def main() -> int:
    """Run S1 from fixed S0 inputs to the four stable S1 output tables."""
    started_at_epoch = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_snv_indel_{os.getpid()}"
    root = INPUT_DATA.project_root()
    stage_root = INPUT_DATA.output_root(root)
    state = STAGE_OUTPUT.start_stage(stage_root, run_id)

    try:
        (
            variants,
            mapping,
            membership,
            localizations,
            stage_root,
            input_paths,
        ) = INPUT_DATA.load_inputs(root)
        master, audits, event_locations, qc_rows = ANALYSIS.build_tables(
            mapping,
            membership,
            variants,
            localizations,
        )
        output_paths = STAGE_OUTPUT.publish_tables(
            stage_root,
            master,
            audits,
            event_locations,
            qc_rows,
        )
        counts_by_source = ANALYSIS.source_counts(mapping, master)
        STAGE_OUTPUT.write_stage_evidence(
            project_root=root,
            stage_root=stage_root,
            run_id=run_id,
            started_at_epoch=started_at_epoch,
            input_paths=input_paths,
            input_row_counts={
                "input_variant_master": len(variants),
                "input_variant_protein_event_map": len(mapping),
                "input_event_membership": len(membership),
                "subcellular_location_annotation": len(localizations),
            },
            output_paths=output_paths,
            output_row_counts={
                "event_transcript_master": len(master),
                "transcript_selection_audit": len(audits),
                "event_subcellular_location": len(event_locations),
                "s1_qc": len(qc_rows),
            },
            counts_by_source=counts_by_source,
        )
        STAGE_OUTPUT.complete_stage(stage_root, run_id)
    except BaseException as error:
        STAGE_OUTPUT.fail_stage(stage_root, state, error)
        raise

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
