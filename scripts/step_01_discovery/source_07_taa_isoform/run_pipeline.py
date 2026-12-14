# Biological logic | Tumor-associated isoforms | S0–S4
# Measure recurrent tumor-associated transcript overexpression in complete tumor–normal pairs.
# Resolve coding isoforms, generate native peptide windows and test whether their reference
# carriers are confined to the admitted transcript set.
# These sequences arise from differential isoform expression without requiring a
# somatic mutation.

"""Run 05_TAA from S0 through S4. No HLA predictions are run here."""

from pathlib import Path
import sys

SOURCE_DIR = Path(__file__).resolve().parent
ROOT = SOURCE_DIR.parents[2]
sys.path.insert(0, str(ROOT))
from scripts.step_01_discovery.shared.discovery import run_stages  # noqa: E402 - checkout root added above

# Parameters
BRANCH = "05_TAA"
CORES = 4
BASE = ROOT / "02_publication_mainline" / BRANCH
OUTPUT = BASE / "02_output"

if __name__ == "__main__":
    run_stages(
        SOURCE_DIR, BRANCH, OUTPUT, {"TAA_CORES": str(CORES), "TAA_MAINLINE_ROOT": str(BASE)}
    )
