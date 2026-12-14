# Biological logic | RNA editing | S0–S4
# Use the paired RNA calls for the selected cohort, adding matched DNA evidence only
# for the discovery subset.
# Keep the two cohort denominators and outputs separate.
# Carry eligible sites through transcript projection, coding confirmation, peptide generation and
# self-reference screening.

"""Run 04_editing from S0 through S4. No HLA predictions are run here."""

from pathlib import Path
import sys

SOURCE_DIR = Path(__file__).resolve().parent
ROOT = SOURCE_DIR.parents[2]
sys.path.insert(0, str(ROOT))
from scripts.step_01_discovery.shared.discovery import STAGES, run_stages  # noqa: E402 - checkout root added above

# Parameters
BRANCH = "04_editing"
CORES = 4
BASE = ROOT / "02_publication_mainline" / BRANCH

COHORT = "rna376"  # Use discovery23 for RNA pairs with matched DNA evidence.
INPUT = BASE / "01_input"
OUTPUT = BASE / "02_output" / COHORT
REFERENCES = {
    "EDITING_GRCH38_FASTA": "GRCh38.primary_assembly.genome.fa",
    "EDITING_GENCODE_GTF": "gencode.v49.primary_assembly.annotation.gtf",
    "EDITING_GENCODE_PROTEIN_FASTA": "gencode.v49.pc_translations.fa.gz",
    "EDITING_SUBCELLULAR_LOCATION_TSV": "uniprotkb_human_reviewed_subcellular_location.tsv",
    "EDITING_GENCODE_TRANSLATION_FASTA": "gencode.v49.pc_translations.fa",
    "EDITING_UNIPROT_FASTA": "UP000005640_9606.fasta",
    "EDITING_UNIPROT_ISOFORMS_FASTA": "UP000005640_9606_additional.fasta.gz",
}


def paired_inputs():
    if COHORT not in {"rna376", "discovery23"}:
        raise ValueError("Choose the paired RNA or the matched DNA discovery cohort")
    dna = COHORT == "discovery23"
    pairs = "paired_discovery23.tsv" if dna else "paired_376.tsv"
    env = dict(
        EDITING_PROJECT_ROOT=str(ROOT),
        EDITING_S0_INPUT_DIR=str(INPUT),
        EDITING_RUN_OUTPUT_ROOT=str(OUTPUT),
        EDITING_COHORT_ID=COHORT,
        EDITING_PAIRED_MANIFEST=str(INPUT / "manifests" / pairs),
        EDITING_DNA_FILTER="1" if dna else "0",
        EDITING_CORES=str(CORES),
        EDITING_S0_WORKERS=str(CORES),
    )
    if dna:
        env["EDITING_DNA_MANIFEST"] = str(INPUT / "manifests/dna_discovery23.tsv")
    for i, stage in enumerate(STAGES):
        env[f"EDITING_S{i}_OUTPUT_ROOT"] = str(OUTPUT / f"{i:02d}_{stage}")
    env["EDITING_PAIRED_S0_DIR"] = env["EDITING_S0_OUTPUT_ROOT"]
    env.update({variable: str(INPUT / "reference" / file) for variable, file in REFERENCES.items()})
    return env


if __name__ == "__main__":
    run_stages(SOURCE_DIR, BRANCH, OUTPUT, paired_inputs())
