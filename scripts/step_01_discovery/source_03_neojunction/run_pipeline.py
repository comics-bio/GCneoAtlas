# Biological logic | Neojunctions | S0–S4
# Discover unannotated splice junctions in paired tumor and normal RNA, retain recurrent
# gene-linked events after normal-tissue screening, then project compatible transcripts.
# Reconstruct altered coding sequences before generating peptides and applying reference and
# transcript-expression filters.

"""Run 03_splicing from S0 through S4. No HLA predictions are run here."""

from pathlib import Path
import sys

SOURCE_DIR = Path(__file__).resolve().parent
ROOT = SOURCE_DIR.parents[2]
sys.path.insert(0, str(ROOT))
from scripts.step_01_discovery.shared.discovery import run_stages  # noqa: E402 - checkout root added above

# Parameters
BRANCH = "03_splicing"
CORES = 4
BASE = ROOT / "02_publication_mainline" / BRANCH
OUTPUT = BASE / "02_output"

if __name__ == "__main__":
    run_stages(
        SOURCE_DIR,
        BRANCH,
        OUTPUT,
        {"SPLICING_CORES": str(CORES), "SPLICING_S0_ROOT": str(OUTPUT / "00_event_frequency")},
    )
