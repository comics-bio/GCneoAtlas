# Biological logic | Retained introns | S0–S4
# Derive retained-intron carriers from paired rMATS counts, map each recurrent event to its
# annotated retained isoforms and reconstruct the coding path.
# Keep intron-derived HLA-I windows only after source-aware protein screening and
# isoform admission.
# The patient set is specific to each event.

"""Run 03b_RI from S0 through S4. No HLA predictions are run here."""

from pathlib import Path
import sys

SOURCE_DIR = Path(__file__).resolve().parent
ROOT = SOURCE_DIR.parents[2]
sys.path.insert(0, str(ROOT))
from scripts.step_01_discovery.shared.discovery import run_stages  # noqa: E402 - checkout root added above

# Parameters
BRANCH = "03b_RI"
BASE = ROOT / "02_publication_mainline" / BRANCH
OUTPUT = BASE

if __name__ == "__main__":
    run_stages(
        SOURCE_DIR,
        BRANCH,
        OUTPUT,
        {
            "RI_PIPELINE_OUTPUT_ROOT": str(OUTPUT),
            "RI_FORMAL_PAIR_MANIFEST": str(ROOT / "data/paired_samples.tsv"),
        },
    )
