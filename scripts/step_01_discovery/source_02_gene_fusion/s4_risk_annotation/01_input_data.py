# Biological logic | Gene fusions | S4 Reference and risk assessment
# Validate S3 HLA-I occurrences, including peptide length, nucleotide sequence and
# junction evidence.
# Resolve protein and transcript FASTA inputs separately so the subsequent amino acid and coding
# nucleotide searches use the intended reference populations.

"""Read and validate Fusion S4 occurrences and registered references.

Upstream S3 admission uses stage state, artifact identity, paths, sizes and TSV
row counts. File-content hashes are deliberately neither calculated nor
validated.
"""

from __future__ import annotations

import csv
import gzip
import json
import os
from pathlib import Path

from Bio.Seq import Seq

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
S3_STAGE_ID = "S3"
GENCODE_ROOT_DEFAULT = Path("/opt/gcneo/data/refdata/gencode_ref_v49")
GENCODE_ROOT_ENV = "FUSION_GENCODE_V49_DIR"
GENOME_FASTA_NAME = "GRCh38.primary_assembly.genome.fa"
GENCODE_GTF_NAME = "gencode.v49.primary_assembly.annotation.gtf"
TRANSCRIPT_FASTA_NAME = "gencode.v49.transcripts.fa"
PROTEIN_FASTA_NAME = "gencode.v49.pc_translations.fa"
ALLOWED_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_CONTEXT_NUCLEOTIDES = frozenset("ACGTN")
SCREENABLE_NUCLEOTIDES = frozenset("ACGT")
HLA_I_LENGTHS = frozenset({8, 9, 10, 11})
HLA_II_LENGTHS = frozenset(range(13, 26))
WT_CONTROL_POLICY = "no_one_to_one_wt_for_fusion_junction"
# =============================================================================

OCCURRENCE_COLUMNS = (
    "source_id",
    "gene_symbol",
    "gene_symbol_5prime",
    "gene_symbol_3prime",
    "event_id",
    "transcript_id",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "junction_offset_nt_0based",
    "mhc_class",
    "peptide_sequence",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "contains_target_site",
    "junction_overlap_class",
    "mutant_peptide_coding_nt",
    "wt_control_peptide",
    "wt_control_coding_nt",
    "wt_control_policy",
)
OCCURRENCE_KEY_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "peptide_sequence",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read one UTF-8 TSV with a unique, nonblank header."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Missing TSV: {path}")
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or ())
        if not fields or any(not field for field in fields) or len(fields) != len(set(fields)):
            raise ValueError(f"Malformed TSV header: {path}")
        return list(reader)


def count_tsv_rows(path: Path) -> int:
    """Count TSV data rows without materializing the table."""
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _ in handle)


def validate_s3_completion(
    stage_root: Path,
    project_root: Path,
    required_artifacts: dict[str, Path],
) -> dict[str, object]:
    """Admit the sealed S3 bundle without content-hash verification."""
    stage_root = Path(stage_root)
    project_root = Path(project_root).resolve()
    if (stage_root / ".running").exists() or (stage_root / ".failed").exists():
        raise RuntimeError(f"Upstream stage is incomplete or failed: {stage_root}")
    done_path = stage_root / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing upstream completion seal: {done_path}")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        payload.get("status") != "complete"
        or payload.get("blocking_qc_status") != "pass"
        or payload.get("stage_id") != S3_STAGE_ID
        or not str(payload.get("run_id", "")).strip()
    ):
        raise ValueError(f"Invalid upstream completion seal: {done_path}")

    manifest_path = stage_root / "logs" / "05_output_manifest.tsv"
    manifest = read_tsv(manifest_path)
    required_columns = {
        "run_id",
        "source_id",
        "stage_id",
        "artifact_id",
        "artifact_path",
        "file_size_bytes",
        "row_count",
    }
    missing_columns = sorted(required_columns - set(manifest[0] if manifest else ()))
    if not manifest or missing_columns:
        raise ValueError(
            f"S3 output manifest is empty or missing columns {missing_columns}: {manifest_path}"
        )

    by_artifact: dict[str, dict[str, str]] = {}
    seen_keys: set[tuple[str, str, str, str]] = set()
    for row_number, row in enumerate(manifest, start=2):
        key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen_keys:
            raise ValueError(
                f"Blank or duplicate S3 output-manifest key at row {row_number}: {key}"
            )
        if key[0] != str(payload["run_id"]).strip() or key[1] != SOURCE_ID or key[2] != S3_STAGE_ID:
            raise ValueError(
                f"S3 output-manifest stage identity mismatch at row {row_number}: {key}"
            )
        seen_keys.add(key)
        artifact_id = key[-1]
        if artifact_id in by_artifact:
            raise ValueError(f"Duplicate S3 artifact_id: {artifact_id}")
        by_artifact[artifact_id] = row

        declared = Path(str(row["artifact_path"]).strip())
        resolved = (
            declared.resolve() if declared.is_absolute() else (project_root / declared).resolve()
        )
        if resolved != project_root and project_root not in resolved.parents:
            raise ValueError(
                f"S3 output artifact escapes project root at row {row_number}: {declared}"
            )
        if not resolved.is_file():
            raise FileNotFoundError(
                f"S3 output artifact is missing at row {row_number}: {resolved}"
            )
        observed_size = str(resolved.stat().st_size)
        observed_rows = str(count_tsv_rows(resolved)) if resolved.suffix == ".tsv" else ""
        if str(row["file_size_bytes"]).strip() != observed_size:
            raise ValueError(f"S3 output artifact size differs from manifest: {resolved}")
        if str(row["row_count"]).strip() != observed_rows:
            raise ValueError(f"S3 output artifact row count differs from manifest: {resolved}")

    missing_artifacts = sorted(set(required_artifacts) - set(by_artifact))
    if missing_artifacts:
        raise ValueError(f"S3 output manifest lacks required artifacts: {missing_artifacts}")
    for artifact_id, expected_path in required_artifacts.items():
        declared = Path(str(by_artifact[artifact_id]["artifact_path"]).strip())
        resolved = (
            declared.resolve() if declared.is_absolute() else (project_root / declared).resolve()
        )
        if resolved != Path(expected_path).resolve():
            raise ValueError(
                "S3 required artifact path differs from the S4 input contract: "
                f"{artifact_id};declared={resolved};"
                f"expected={Path(expected_path).resolve()}"
            )
    return payload


def _first_nonempty_line(path: Path) -> str:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if line:
                return line
    return ""


def resolve_runtime_file(
    default: Path,
    environment_key: str,
    suffixes: tuple[str, ...],
) -> Path:
    """Resolve one registered reference override after file-type validation."""
    path = Path(os.environ.get(environment_key, str(default))).expanduser()
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing runtime file for {environment_key}: {path}")
    if not any(str(path).endswith(suffix) for suffix in suffixes):
        raise ValueError(f"Unexpected file type for {environment_key}: {path}")
    first_line = _first_nonempty_line(path)
    if not first_line.startswith(">"):
        raise ValueError(f"Malformed FASTA for {environment_key}: {path}")
    if "OX=9606" not in first_line and "Homo sapiens" not in first_line:
        raise ValueError(
            f"UniProt reference is not labeled Homo sapiens for {environment_key}: {path}"
        )
    return path


def resolve_gencode_transcript_fasta() -> Path:
    """Validate the pinned GRCh38.p14/GENCODE v49 bundle used by S4."""
    root = Path(os.environ.get(GENCODE_ROOT_ENV, str(GENCODE_ROOT_DEFAULT)))
    root = root.expanduser()
    genome_fasta = root / GENOME_FASTA_NAME
    gtf_path = root / GENCODE_GTF_NAME
    transcript_fasta = root / TRANSCRIPT_FASTA_NAME
    required = (
        genome_fasta,
        gtf_path,
        transcript_fasta,
        root / PROTEIN_FASTA_NAME,
    )
    missing = [path for path in required if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise FileNotFoundError(
            "Incomplete GRCh38.p14/GENCODE v49 Fusion reference bundle: "
            + ", ".join(str(path) for path in missing)
        )
    if not _first_nonempty_line(genome_fasta).startswith(">chr"):
        raise ValueError(
            f"Fusion GRCh38 reference does not use expected chr contigs: {genome_fasta}"
        )
    first_gtf_record = ""
    with gtf_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line and not line.startswith("#"):
                first_gtf_record = line.rstrip("\n")
                break
    if len(first_gtf_record.split("\t")) != 9:
        raise ValueError(f"Malformed GENCODE v49 GTF: {gtf_path}")
    if not _first_nonempty_line(transcript_fasta).startswith(">ENST"):
        raise ValueError(f"Unexpected GENCODE v49 transcript FASTA: {transcript_fasta}")
    return transcript_fasta


def _is_true(value: object) -> bool:
    return value is True or str(value).strip().lower() == "true"


def validate_occurrences(
    occurrences: list[dict[str, str]],
    *,
    peptide_lengths: tuple[int, ...] | None = None,
) -> list[dict[str, str]]:
    """Validate the complete S3 occurrence relation and return HLA-I rows."""
    observed_columns = set(occurrences[0]) if occurrences else set()
    missing_columns = sorted(set(OCCURRENCE_COLUMNS) - observed_columns)
    if missing_columns:
        raise ValueError(f"Fusion S3 peptide occurrence missing columns: {missing_columns}")

    seen_keys: set[tuple[str, ...]] = set()
    hla_i: list[dict[str, str]] = []
    for row_number, row in enumerate(occurrences, start=2):
        key = tuple(str(row[field]).strip() for field in OCCURRENCE_KEY_COLUMNS)
        if any(not value for value in key) or key in seen_keys:
            raise ValueError(
                f"Blank or duplicate Fusion peptide occurrence key at row {row_number}: {key}"
            )
        seen_keys.add(key)
        if str(row["source_id"]).strip() != SOURCE_ID:
            raise ValueError(f"Non-Fusion S3 occurrence at row {row_number}")
        mhc_class = str(row["mhc_class"]).strip()
        if mhc_class not in {"HLA_I", "HLA_II"}:
            raise ValueError(f"Invalid MHC class at row {row_number}: {mhc_class}")

        peptide = str(row["peptide_sequence"]).strip().upper()
        coding_nt = str(row["mutant_peptide_coding_nt"]).strip().upper()
        invalid_aa = sorted(set(peptide) - ALLOWED_AMINO_ACIDS)
        invalid_nt = sorted(set(coding_nt) - ALLOWED_CONTEXT_NUCLEOTIDES)
        try:
            peptide_length = int(row["peptide_length"])
            peptide_start = int(row["peptide_start_aa_1based"])
            peptide_end = int(row["peptide_end_aa_1based"])
            orf_start = int(row["orf_start_aa_1based"])
            orf_end = int(row["orf_end_aa_1based"])
            reading_frame = int(row["reading_frame"])
            junction_nt0 = int(row["junction_offset_nt_0based"])
        except ValueError as error:
            raise ValueError(
                f"Non-integer Fusion S3 occurrence coordinate at row {row_number}"
            ) from error
        allowed_lengths = (
            (HLA_I_LENGTHS if peptide_lengths is None else peptide_lengths)
            if mhc_class == "HLA_I"
            else HLA_II_LENGTHS
        )
        if (
            not peptide
            or invalid_aa
            or peptide_length != len(peptide)
            or peptide_length not in allowed_lengths
        ):
            raise ValueError(f"Invalid Fusion peptide at row {row_number}")
        if (
            not coding_nt
            or invalid_nt
            or len(coding_nt) != peptide_length * 3
            or str(Seq(coding_nt).translate()) != peptide
        ):
            raise ValueError(f"Fusion peptide coding-NT translation mismatch at row {row_number}")
        if reading_frame not in (0, 1, 2) or not 1 <= orf_start <= orf_end:
            raise ValueError(f"Invalid Fusion ORF/frame at row {row_number}")
        if (
            peptide_start < 1
            or peptide_end - peptide_start + 1 != peptide_length
            or peptide_end > orf_end - orf_start + 1
        ):
            raise ValueError(f"Invalid Fusion peptide interval at row {row_number}")
        if not (peptide_start - 1) * 3 < junction_nt0 < peptide_end * 3:
            raise ValueError(f"Fusion peptide does not span exact junction at row {row_number}")
        expected_overlap = "between_codon" if junction_nt0 % 3 == 0 else "within_codon"
        if (
            not _is_true(row["contains_target_site"])
            or str(row["junction_overlap_class"]).strip() != expected_overlap
        ):
            raise ValueError(f"Fusion junction annotation mismatch at row {row_number}")
        if (
            str(row["wt_control_peptide"]).strip()
            or str(row["wt_control_coding_nt"]).strip()
            or str(row["wt_control_policy"]).strip() != WT_CONTROL_POLICY
        ):
            raise ValueError(f"Invalid Fusion WT-control policy at row {row_number}")
        if mhc_class == "HLA_I":
            if not set(coding_nt) <= SCREENABLE_NUCLEOTIDES:
                raise ValueError(
                    "HLA-I coding-NT exact-match risk is not evaluable with "
                    f"ambiguous bases at row {row_number}"
                )
            hla_i.append(row)
    return hla_i
