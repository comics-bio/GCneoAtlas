# Biological logic | Gene fusions | S0 Event frequency
# Report how caller records, eligible patients and distinct fusion events pass through a stage.
# Keep counts tied to their named input and output tables.
# A change in the number of records cannot by itself establish a change in the number
# of carriers.

"""Reusable S0-S6 runtime, count-flow and manifest evidence writer."""

from __future__ import annotations

import os
import platform
import time
from datetime import datetime, timezone
from pathlib import Path

from manifests import manifest_rows
from tabular import write_tsv_atomic


def write_stage_evidence(
    *,
    project_root: Path,
    stage_root: Path,
    run_id: str,
    stage_id: str,
    started_at_epoch: float,
    input_paths: dict[str, Path],
    output_paths: dict[str, Path],
    counts_by_source: dict[str, dict[str, int]],
    count_flow: list[dict[str, object]],
    warnings: list[dict[str, object]],
) -> None:
    """Write the six required evidence files beside one stage."""
    ended = time.time()
    log_root = Path(stage_root) / "logs"
    metrics = []
    for source_id, counts in sorted(counts_by_source.items()):
        metrics.append(
            {
                "run_id": run_id,
                "source_id": source_id,
                "stage_id": stage_id,
                "started_at_utc": datetime.fromtimestamp(
                    started_at_epoch, timezone.utc
                ).isoformat(),
                "ended_at_utc": datetime.fromtimestamp(ended, timezone.utc).isoformat(),
                "elapsed_seconds": ended - started_at_epoch,
                "hostname": platform.node() or "unknown",
                "python_version": platform.python_version(),
                "pid": os.getpid(),
                **counts,
            }
        )
    write_tsv_atomic(log_root / "01_run_metrics.tsv", metrics)
    write_tsv_atomic(log_root / "02_record_count_flow.tsv", count_flow)
    warning_rows = warnings or [
        {
            "run_id": run_id,
            "source_id": source_id,
            "stage_id": stage_id,
            "step_id": "stage_complete",
            "warning_code": "none",
            "warning_message": "",
        }
        for source_id in sorted(counts_by_source)
    ]
    write_tsv_atomic(log_root / "03_warnings.tsv", warning_rows)
    input_rows = []
    output_rows = []
    for source_id in sorted(counts_by_source):
        input_rows.extend(manifest_rows(project_root, input_paths, run_id, source_id, stage_id))
        output_rows.extend(manifest_rows(project_root, output_paths, run_id, source_id, stage_id))
    write_tsv_atomic(log_root / "04_input_manifest.tsv", input_rows)
    write_tsv_atomic(log_root / "05_output_manifest.tsv", output_rows)
    (log_root / "stage.log").write_text(
        f"run_id={run_id}\nstage_id={stage_id}\nstatus=complete\nelapsed_seconds={ended - started_at_epoch:.6f}\n",
        encoding="utf-8",
        newline="\n",
    )
