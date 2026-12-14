# Biological logic | Shared discovery methods
# Run S0–S4 in order for one source and export only included HLA-I sequences of 8–11 amino acids.
# Use each branch's membership and MHC field conventions.
# Deduplicate exact sequence only in the prediction list and keep the original event
# and position tables intact.

"""Run the five discovery stages in separate interpreters, then export exact HLA-I sequences."""

import csv
import os
from pathlib import Path
import re
import subprocess
import sys

# Parameters
ROOT = Path(__file__).resolve().parents[3]
STAGES = ("event_frequency", "event_transcript", "sequence_context", "peptide", "risk_annotation")


def retained_peptides(membership, branch):
    """Keep source decisions intact and collapse only identical prediction inputs."""
    snv = branch == "01_SNV_INDEL"
    status = "candidate_status" if snv else "candidate_membership_status"
    required = {"peptide_sequence", "peptide_length", status}
    if branch != "05_TAA":
        required.add("mhc_class")
    sequences = set()
    with membership.open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        header = rows.fieldnames or []
        if len(header) != len(set(header)):
            raise ValueError("Duplicate S4 column name")
        if not required.issubset(header):
            raise ValueError(f"Missing S4 columns: {required - set(rows.fieldnames or [])}")
        for row in rows:
            if row[status] not in {"included", "excluded"}:
                raise ValueError(f"Unrecognized S4 membership on line {rows.line_num}")
            if row[status] != "included":
                continue
            if branch != "05_TAA":
                class_i, class_ii = ("HLA-I", "HLA-II") if snv else ("HLA_I", "HLA_II")
                if row["mhc_class"] == class_ii:
                    continue
                if row["mhc_class"] != class_i:
                    raise ValueError(f"Unknown MHC class on line {rows.line_num}")
            seq = row["peptide_sequence"]
            if len(seq) != int(row["peptide_length"]):
                raise ValueError(f"Length mismatch on line {rows.line_num}")
            if branch == "05_TAA" and not 8 <= len(seq) <= 11:
                continue
            if not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{8,11}", seq):
                raise ValueError(f"Invalid HLA-I sequence on line {rows.line_num}")
            sequences.add(seq)
    return sorted(sequences)


def export_peptides(output, branch):
    s4 = output / "04_risk_annotation"
    peptides = retained_peptides(s4 / "02_candidate_membership.tsv", branch)
    target = s4 / "peptides.txt"
    target.write_text("".join(p + "\n" for p in peptides), encoding="utf-8", newline="\n")
    print(f"{branch} retained {len(peptides)} exact HLA-I sequences in {target}")
    return target


def run_stages(source_dir, branch, output, environment):
    """One subprocess per stage avoids collisions between numbered modules."""
    if not __debug__:
        raise RuntimeError("Keep scientific checks enabled when running discovery")
    if os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        raise RuntimeError("Remove PYTHONOPTIMIZE to keep stage checks enabled")
    env = dict(os.environ, **environment)
    env["PYTHONPATH"] = str(ROOT) + os.pathsep + env.get("PYTHONPATH", "")
    for key in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "POLARS_MAX_THREADS",
        "BLIS_NUM_THREADS",
    ):
        env[key] = "1"
    for i, name in enumerate(STAGES):
        script = source_dir / f"s{i}_{name}" / f"run_{name}.py"
        print(f"{branch} S{i} {name}", flush=True)
        subprocess.run([sys.executable, "-B", str(script)], cwd=ROOT, env=env, check=True)
    return export_peptides(output, branch)
