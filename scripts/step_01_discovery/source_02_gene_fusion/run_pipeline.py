# Biological logic | Gene fusions | S0–S4
# Start with directional fusion calls in eligible paired samples.
# Apply patient-level recurrence before resolving transcript pairs, reconstructing translated
# junctions and screening their peptides against normal references.
# Multiple records or windows for one breakpoint pair do not create additional carriers.

"""Run 02_fusion from S0 through S4. No HLA predictions are run here."""

from pathlib import Path
import sys

SOURCE_DIR = Path(__file__).resolve().parent
ROOT = SOURCE_DIR.parents[2]
sys.path.insert(0, str(ROOT))
from scripts.step_01_discovery.shared.discovery import run_stages  # noqa: E402 - checkout root added above

# Parameters
BRANCH = "02_fusion"
BASE = ROOT / "02_publication_mainline" / BRANCH
OUTPUT = BASE / "02_output"

if __name__ == "__main__":
    run_stages(SOURCE_DIR, BRANCH, OUTPUT, {})
