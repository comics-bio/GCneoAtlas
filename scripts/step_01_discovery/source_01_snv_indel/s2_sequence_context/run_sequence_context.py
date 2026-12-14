#!/usr/bin/env python3
# Biological logic | SNVs and indels | S2 Sequence reconstruction
# Load the standard reconstruction components and install the reviewed dual-resource
# rules before processing S1.
# Verify that equivalent contexts share one primary representative while different local sequence
# effects remain eligible for separate peptide generation.

"""Run self-contained SNV/INDEL S2 sequence-context reconstruction."""

from __future__ import annotations

import json
import sys
from importlib import import_module
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S2"
LOCAL_COMPONENTS = (
    ("01_input_data", "01_input_data.py"),
    ("02_transcript_models", "02_transcript_models.py"),
    ("03_variant_reconstruction", "03_variant_reconstruction.py"),
    ("05_stage_output", "05_stage_output.py"),
    ("04_context_analysis", "04_context_analysis.py"),
    ("06_dual_resource_rules", "06_dual_resource_rules.py"),
)
# =============================================================================


SCRIPT_ROOT = Path(__file__).resolve().parent
while str(SCRIPT_ROOT) in sys.path:
    sys.path.remove(str(SCRIPT_ROOT))
sys.path.insert(0, str(SCRIPT_ROOT))


def _load_local_components() -> dict[str, object]:
    """Load only numbered modules located beside this entry point."""
    loaded_components: dict[str, object] = {}
    for module_name, filename in LOCAL_COMPONENTS:
        existing = sys.modules.get(module_name)
        existing_path = (
            Path(getattr(existing, "__file__", "")).resolve() if existing is not None else None
        )
        expected = (SCRIPT_ROOT / filename).resolve()
        if existing_path is not None and existing_path != expected:
            sys.modules.pop(module_name, None)
        module = import_module(module_name)
        if Path(module.__file__).resolve() != expected:
            raise ImportError(f"Loaded unexpected SNV/INDEL S2 component: {filename}")
        loaded_components[module_name] = module
    return loaded_components


_COMPONENTS = _load_local_components()
INPUT_DATA = _COMPONENTS["01_input_data"]
TRANSCRIPT_MODELS = _COMPONENTS["02_transcript_models"]
RECONSTRUCTION = _COMPONENTS["03_variant_reconstruction"]
STAGE_OUTPUT = _COMPONENTS["05_stage_output"]
ANALYSIS = _COMPONENTS["04_context_analysis"]
_COMPONENTS["06_dual_resource_rules"].apply_study_rules()

# Stable APIs retained for source-scoped biological tests and interactive review.
ReferenceBundle = INPUT_DATA.ReferenceBundle
translate_coding_sequence = ANALYSIS.translate_coding_sequence
hgvsc_transcript_match_status = ANALYSIS.hgvsc_transcript_match_status
hgvsc_transcript_exclusion = ANALYSIS.hgvsc_transcript_exclusion
unique_index = ANALYSIS.unique_index
apply_reference_guided_reconstruction = ANALYSIS.apply_reference_guided_reconstruction
formalize_tables = ANALYSIS.formalize_tables
reference_translation_systemic_qc = ANALYSIS.reference_translation_systemic_qc
adjudicate_primary_contexts = ANALYSIS.adjudicate_primary_contexts


def main() -> int:
    """Execute S2 from input admission through context/QC publication."""
    exit_code = ANALYSIS.main()
    stage_root = INPUT_DATA.output_root(INPUT_DATA.project_root())
    done = json.loads((stage_root / ".done").read_text(encoding="utf-8"))
    print(
        json.dumps(
            {"run_id": done["run_id"], "status": done["status"]},
            sort_keys=True,
        )
    )
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
