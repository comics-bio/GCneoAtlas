# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Require an available, nonempty GENCODE GTF before classifying expressed isoforms.
# This check establishes that transcript annotation can be read.
# Transcript biotype and the existence of a coding region still have to be determined
# from the features.

"""Check the required reference files before transcript analysis."""

from pathlib import Path


def require_gtf(path: Path):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing GENCODE v49 GTF: {path}")
    return path
