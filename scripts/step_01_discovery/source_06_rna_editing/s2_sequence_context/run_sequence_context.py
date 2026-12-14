#!/usr/bin/env python3
# Biological logic | RNA editing | S2 Sequence reconstruction
# Reconstruct WT and edited coding sequences independently of the earlier consequence annotation.
# Publish only verified missense contexts for peptide generation and account for the other
# site–transcript attempts in the exclusion evidence, including a cohort with no eligible rows.

"""Run the self-contained Editing S2 sequence-context analysis."""

from __future__ import annotations

import importlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

STAGE_ROOT = Path(__file__).resolve().parent
if str(STAGE_ROOT.parents[1]) not in sys.path:
    sys.path.insert(0, str(STAGE_ROOT.parents[1]))


def _local_module(filename: str, module_name: str):
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Editing S2 module: {filename}")
    return module


INPUT_DATA = _local_module(
    "01_input_data.py", "source_06_rna_editing.s2_sequence_context.01_input_data"
)
MODELS = _local_module(
    "02_transcript_models.py",
    "source_06_rna_editing.s2_sequence_context.02_transcript_models",
)
PROJECTION = _local_module(
    "03_event_projection.py", "source_06_rna_editing.s2_sequence_context.03_event_projection"
)
ANALYSIS = _local_module(
    "04_context_analysis.py", "source_06_rna_editing.s2_sequence_context.04_context_analysis"
)
STAGE_OUTPUT = _local_module(
    "05_stage_output.py", "source_06_rna_editing.s2_sequence_context.05_stage_output"
)

# Public aliases retained for focused tests and interactive scientific review.
TranscriptModel = MODELS.TranscriptModel
reverse_complement = MODELS.reverse_complement
translate_nt = MODELS.translate_nt
load_reference_proteins = MODELS.load_reference_proteins
load_transcript_models = MODELS.load_transcript_models
editing_class = PROJECTION.editing_class
format_event_id = PROJECTION.format_event_id
cds_index_for_genomic_position = PROJECTION.cds_index_for_genomic_position
project_event_to_cds = PROJECTION.project_event_to_cds
context_id = ANALYSIS.context_id
build_tables = ANALYSIS.build_tables
read_tsv = INPUT_DATA.read_tsv
CONTEXT_COLUMNS = STAGE_OUTPUT.CONTEXT_COLUMNS
EXCLUSION_COLUMNS = STAGE_OUTPUT.EXCLUSION_COLUMNS
QC_COLUMNS = STAGE_OUTPUT.QC_COLUMNS


def main() -> int:
    project_root = INPUT_DATA.project_root()
    events, paths = INPUT_DATA.load_inputs(project_root)
    stage_root = INPUT_DATA.output_root(project_root)
    models, model_audit = [], []
    if events:
        try:
            import pysam
        except ImportError as error:
            raise RuntimeError("pysam is required for Editing S2") from error
        with pysam.FastaFile(str(paths["genome_fasta"])) as genome_fasta:
            models, model_audit = MODELS.load_transcript_models(
                paths["gencode_gtf"],
                events,
                genome_fasta.fetch,
                paths["protein_fasta"],
            )
    model_status = {str(row["transcript_id"]): str(row["status"]) for row in model_audit}
    contexts, exclusions, qc = ANALYSIS.build_tables(events, models, model_status)
    outputs = STAGE_OUTPUT.publish_tables(stage_root, contexts, exclusions, qc)

    model_failures = sum(row.get("status") != "model_built" for row in model_audit)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_editing_s2_{os.getpid()}"
    print(
        json.dumps(
            {
                "run_id": run_id,
                "status": "complete",
                "n_input": len(events),
                "n_contexts": len(contexts),
                "n_exclusions": len(exclusions),
                "n_model_failures": model_failures,
                "outputs": {key: str(path) for key, path in outputs.items()},
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
