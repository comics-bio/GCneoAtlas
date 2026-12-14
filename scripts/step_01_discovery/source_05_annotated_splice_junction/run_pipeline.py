# Biological logic | Annotated splice junctions | S0–S4
# Evaluate exact GTF-annotated junctions for tumor-selective usage.
# Enumerate their native transcript carriers, translate the annotated coding sequence and require
# evidence that retained peptides arise across the target junction.
# A native sequence identical to its reference can still qualify for origin review.

"""Run 03c_annotated_SJ from S0 through S4. No HLA predictions are run here."""

from pathlib import Path
import sys

SOURCE_DIR = Path(__file__).resolve().parent
ROOT = SOURCE_DIR.parents[2]
sys.path.insert(0, str(ROOT))
from scripts.step_01_discovery.shared.discovery import run_stages  # noqa: E402 - checkout root added above

# Parameters
BRANCH = "03c_annotated_SJ"
CORES = 4
BASE = ROOT / "02_publication_mainline" / BRANCH
OUTPUT = BASE / "02_output"

if __name__ == "__main__":
    run_stages(
        SOURCE_DIR,
        BRANCH,
        OUTPUT,
        {
            "ANNOTATED_SJ_CORES": str(CORES),
            "ANNOTATED_SJ_S0_ROOT": str(OUTPUT / "00_event_frequency"),
        },
    )
