# Biological logic | Annotated splice junctions | S4 Reference and risk assessment
# Check native junction occurrences against the coding contexts and the completed S3 output.
# Verify the peptide and coding span before testing candidate origin.
# Matching WT and candidate amino acid strings is expected for an annotated splice junction.

"""02: Hash-free S2/S3 admission and S4 biological input validation."""

from __future__ import annotations

import csv
import json
from datetime import datetime
from importlib import import_module
from pathlib import Path

import pandas as pd
from Bio.Seq import Seq

_io = import_module("01_io")
require_columns = _io.require_columns


# ======================== PARAMETERS ========================
SHA256_NOT_COMPUTED = "not_computed"
MANIFEST_COLUMNS = (
    "run_id",
    "source_id",
    "stage_id",
    "artifact_id",
    "artifact_path",
    "file_size_bytes",
    "row_count",
    "sha256",
)
HLA_I_LENGTHS = frozenset({8, 9, 10, 11})
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
S3_OCCURRENCE_COLUMNS = (
    "source_id",
    "event_id",
    "gene_symbol",
    "transcript_id",
    "reconstruction_id",
    "neo_sj_id",
    "neo_sj_gene_lineage_id",
    "kwok_topology",
    "context_type",
    "projection_model",
    "projection_context",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "projection_evidence_tier",
    "orf_status",
    "nmd_status",
    "rna_surveillance_prediction",
    "translation_evidence_tier",
    "strand",
    "carrier_patients",
    "eligible_paired_patients",
    "positive_sample_rate",
    "positive_sample_percent",
    "hard_normal_tissue_exclusion",
    "target_organ_background_flag",
    "immune_privileged_expression_flag",
    "any_parent_tissue_not_evaluable",
    "mut_junction_offset0",
    "mut_cds_start0",
    "peptide_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "contains_target_site",
    "junction_overlap_class",
    "peptide_origin",
    "mutant_peptide_coding_nt",
    "wt_control_peptide",
    "wt_control_coding_nt",
    "wt_control_policy",
)
OCCURRENCE_KEY = (
    "source_id",
    "event_id",
    "reconstruction_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
)
# ============================================================


def _read_manifest(path: Path) -> list[dict[str, str]]:
    if not Path(path).is_file():
        raise FileNotFoundError(f"Missing artifact manifest: {path}")
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    if tuple(reader.fieldnames or ()) != MANIFEST_COLUMNS:
        raise ValueError(f"Unexpected artifact manifest schema: {path}")
    if not rows:
        raise ValueError(f"Empty artifact manifest: {path}")
    return rows


def _read_done(stage_root: Path, stage_id: str) -> dict[str, object]:
    root = Path(stage_root).resolve()
    if (root / ".running").exists() or (root / ".failed").exists():
        raise RuntimeError(f"{stage_id} is incomplete or failed: {root}")
    done_path = root / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing {stage_id} completion seal: {done_path}")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        payload.get("stage_id") != stage_id
        or payload.get("status") != "complete"
        or payload.get("blocking_qc_status") != "pass"
    ):
        raise ValueError(f"Invalid {stage_id} completion seal: {done_path}")
    if payload.get("output_manifest_sha256") != SHA256_NOT_COMPUTED:
        raise ValueError(f"{stage_id} completion seal must disable manifest hashing")
    return payload


def resolve_manifest_path(project_root: Path, declared_path: object) -> Path:
    text = str(declared_path).strip()
    if not text:
        raise ValueError("artifact manifest contains a blank path")
    declared = Path(text)
    root = Path(project_root).resolve()
    resolved = declared.resolve() if declared.is_absolute() else (root / declared).resolve()
    if not declared.is_absolute() and resolved != root and root not in resolved.parents:
        raise ValueError(f"artifact manifest path escapes project root: {declared}")
    return resolved


def _artifact_row(
    rows: list[dict[str, str]],
    *,
    artifact_id: str,
    expected_path: Path,
    project_root: Path,
    stage_id: str,
    run_id: object,
) -> dict[str, str]:
    matches = [row for row in rows if row["artifact_id"] == artifact_id]
    if len(matches) != 1:
        raise ValueError(f"{stage_id} manifest must contain one {artifact_id}")
    row = matches[0]
    if (
        row["source_id"] != "Annotated_SJ"
        or row["stage_id"] != stage_id
        or row["run_id"] != str(run_id)
    ):
        raise ValueError(f"{stage_id} manifest identity mismatch for {artifact_id}")
    expected = Path(expected_path).resolve()
    if resolve_manifest_path(project_root, row["artifact_path"]) != expected:
        raise ValueError(f"{stage_id} manifest path differs for {artifact_id}")
    if row["sha256"] != SHA256_NOT_COMPUTED:
        raise ValueError(f"{stage_id} artifact hashing must be disabled: {artifact_id}")
    if not expected.is_file():
        raise FileNotFoundError(f"Missing {stage_id} artifact {artifact_id}: {expected}")
    if int(row["file_size_bytes"]) != expected.stat().st_size:
        raise ValueError(f"{stage_id} artifact size differs for {artifact_id}")
    return row


def admit_s4_inputs(
    project_root: Path,
    s2_root: Path,
    s3_root: Path,
    sequence_context_path: Path,
    peptide_occurrence_path: Path,
) -> dict[str, object]:
    """Admit the exact no-hash S2->S3 lineage by identity, path, and size."""
    s2_done = _read_done(s2_root, "S2")
    s3_done = _read_done(s3_root, "S3")
    s2_outputs = _read_manifest(Path(s2_root) / "logs" / "05_output_manifest.tsv")
    s3_inputs = _read_manifest(Path(s3_root) / "logs" / "04_input_manifest.tsv")
    s3_outputs = _read_manifest(Path(s3_root) / "logs" / "05_output_manifest.tsv")

    s2_context = _artifact_row(
        s2_outputs,
        artifact_id="sequence_context_master",
        expected_path=sequence_context_path,
        project_root=project_root,
        stage_id="S2",
        run_id=s2_done["run_id"],
    )
    s3_parent_context = _artifact_row(
        s3_inputs,
        artifact_id="s2_sequence_context",
        expected_path=sequence_context_path,
        project_root=project_root,
        stage_id="S3",
        run_id=s3_done["run_id"],
    )
    _artifact_row(
        s3_inputs,
        artifact_id="s2_done",
        expected_path=Path(s2_root) / ".done",
        project_root=project_root,
        stage_id="S3",
        run_id=s3_done["run_id"],
    )
    s3_occurrence = _artifact_row(
        s3_outputs,
        artifact_id="peptide_occurrence",
        expected_path=peptide_occurrence_path,
        project_root=project_root,
        stage_id="S3",
        run_id=s3_done["run_id"],
    )
    if (
        s2_context["file_size_bytes"] != s3_parent_context["file_size_bytes"]
        or s2_context["row_count"] != s3_parent_context["row_count"]
    ):
        raise ValueError("S3 did not consume the currently sealed S2 context artifact")
    s2_completed = datetime.fromisoformat(str(s2_done["completed_at_utc"]))
    s3_completed = datetime.fromisoformat(str(s3_done["completed_at_utc"]))
    if s3_completed < s2_completed:
        raise ValueError("S3 completion predates its admitted S2 parent")
    return {
        "s2_done": s2_done,
        "s3_done": s3_done,
        "s2_context_row_count": int(s2_context["row_count"]),
        "s3_occurrence_row_count": int(s3_occurrence["row_count"]),
    }


def validate_observed_row_count(
    observed: int,
    expected: int,
    label: str,
) -> None:
    if int(observed) != int(expected):
        raise ValueError(
            f"{label} row count differs from admitted manifest: "
            f"observed={observed};expected={expected}"
        )


def validate_s4_tables(contexts: pd.DataFrame, hla_i: pd.DataFrame) -> None:
    """Validate S4 biological keys, lineage, peptide lengths, and NT/AA parity."""
    if tuple(hla_i.columns) != S3_OCCURRENCE_COLUMNS:
        raise ValueError("S3 peptide occurrence schema differs from the S4 contract")
    require_columns(
        contexts,
        {
            "source_id",
            "reconstruction_id",
            "canonical_gene_id",
            "reference_sequence",
            "context_qc_status",
        },
        "S2 sequence context",
    )
    if contexts["reconstruction_id"].astype(str).duplicated().any():
        raise ValueError("S2 sequence context has duplicate reconstruction IDs")
    if not contexts["source_id"].astype(str).eq("Annotated_SJ").all():
        raise ValueError("S2 sequence context contains a foreign source_id")
    if not contexts["context_qc_status"].astype(str).eq("pass").all():
        raise ValueError("S2 sequence context contains a non-pass context")
    if hla_i.empty:
        return
    if not hla_i["source_id"].astype(str).eq("Annotated_SJ").all():
        raise ValueError("S3 HLA-I input contains a foreign source_id")
    if not hla_i["mhc_class"].astype(str).eq("HLA_I").all():
        raise ValueError("S4 retained a non-HLA-I occurrence")
    key = hla_i.loc[:, list(OCCURRENCE_KEY)].astype(str)
    if key.apply(lambda column: column.str.strip().eq("")).any(axis=None):
        raise ValueError("S3 HLA-I occurrence contains a blank formal key")
    if key.duplicated().any():
        raise ValueError("S3 HLA-I occurrence contains duplicate formal keys")
    context_ids = set(contexts["reconstruction_id"].astype(str))
    foreign = set(hla_i["reconstruction_id"].astype(str)) - context_ids
    if foreign:
        raise ValueError(f"S3 HLA-I occurrences have foreign S2 contexts: {len(foreign)}")

    lengths = pd.to_numeric(hla_i["peptide_length"], errors="raise").astype(int)
    peptides = hla_i["peptide_sequence"].astype(str).str.upper()
    if not lengths.isin(HLA_I_LENGTHS).all():
        raise ValueError("S4 input contains a peptide outside 8-11 aa")
    if not peptides.str.len().eq(lengths).all():
        raise ValueError("S4 input peptide length does not match its sequence")
    if peptides.map(lambda peptide: bool(set(peptide) - STANDARD_AMINO_ACIDS)).any():
        raise ValueError("S4 input contains a non-standard amino acid")
    unique_slices = hla_i.loc[:, ["peptide_sequence", "mutant_peptide_coding_nt"]].drop_duplicates()
    for peptide, coding_nt in unique_slices.itertuples(index=False, name=None):
        nucleotide = str(coding_nt).upper()
        if len(nucleotide) != 3 * len(str(peptide)):
            raise ValueError("S4 mutant peptide coding NT has an invalid length")
        if str(Seq(nucleotide).translate()) != str(peptide):
            raise ValueError("S4 mutant peptide coding NT does not translate to peptide")
