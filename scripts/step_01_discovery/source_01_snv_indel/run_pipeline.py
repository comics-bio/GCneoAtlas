# Biological logic | SNVs and indels | S0–S4
# Follow recurrent protein changes from COSMIC v104 and expanded cBioPortal through transcript
# selection, sequence reconstruction and reference screening.
# Keep the two resource denominators separate.
# Only the final prediction input collapses identical retained HLA-I peptides across events.

"""Run the COSMIC v104 and expanded cBioPortal mutation analysis from S0 through S4."""

from pathlib import Path
import sys

SOURCE_DIR = Path(__file__).resolve().parent
ROOT = SOURCE_DIR.parents[2]
sys.path.insert(0, str(ROOT))
from scripts.step_01_discovery.shared.discovery import STAGES, run_stages  # noqa: E402 - checkout root added above

# Parameters
BRANCH = "01_SNV_INDEL"
BASE = ROOT / "02_publication_mainline" / BRANCH
OUTPUT = BASE / "02_output"

REFERENCES = Path("/opt/gcneo/data/refdata")

if __name__ == "__main__":
    environment = {
        "SNV_INDEL_PROJECT_ROOT": str(ROOT),
        "SNV_INDEL_GRCH38_REFERENCE_DIR": str(REFERENCES / "gencode_ref_v49"),
        "SNV_INDEL_GRCH37_REFERENCE_DIR": str(REFERENCES / "gencode_ref_v49/GRCh37_mapping"),
        "SNV_INDEL_SUBCELLULAR_LOCATION_TSV": str(
            REFERENCES / "Uniprot/uniprotkb_human_reviewed_subcellular_location.tsv"
        ),
        "SNV_INDEL_UNIPROT_PRIMARY_FASTA": str(REFERENCES / "Uniprot/UP000005640_9606.fasta"),
        "SNV_INDEL_UNIPROT_ADDITIONAL_FASTA": str(
            REFERENCES / "Uniprot/UP000005640_9606_additional.fasta.gz"
        ),
    }

    for index, stage in enumerate(STAGES):
        environment[f"SNV_INDEL_S{index}_OUTPUT_ROOT"] = str(OUTPUT / f"{index:02d}_{stage}")
    run_stages(SOURCE_DIR, BRANCH, OUTPUT, environment)
