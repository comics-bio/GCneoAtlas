# Biological logic | Gene fusions | S1 Event and transcript interpretation
# Load the S0 carrier links and membership decisions alongside the versioned GENCODE v49
# transcript registry and reviewed gene localization data.
# Verify the upstream evidence before assigning either fusion partner to a transcript.

"""Read and validate the declared Fusion S1 biological inputs.

Input grain:
- one S0 event-membership row per directional exact-breakpoint event;
- one S0 carrier row per admitted caller source record;
- one GENCODE record per transcript/exon/CDS feature;
- one localization row per reviewed gene-accession-location annotation.

S0 admission checks the completion state, explicit artifact inventory, paths,
file sizes and TSV row counts. Content hashes are deliberately not validated.
"""

from __future__ import annotations

import csv
import json
import os
import re
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
REFERENCE_ROOT_DEFAULT = Path("/opt/gcneo/data/refdata/gencode_ref_v49")
REFERENCE_ROOT_ENV = "FUSION_GENCODE_V49_DIR"
GENOME_FASTA_NAME = "GRCh38.primary_assembly.genome.fa"
GENCODE_GTF_NAME = "gencode.v49.primary_assembly.annotation.gtf"
TRANSCRIPT_FASTA_NAME = "gencode.v49.transcripts.fa"
PROTEIN_FASTA_NAME = "gencode.v49.pc_translations.fa"

LOCALIZATION_DEFAULT = Path(
    "/opt/gcneo/data/refdata/Uniprot/uniprotkb_human_reviewed_subcellular_location.tsv"
)
LOCALIZATION_ENV = "FUSION_SUBCELLULAR_LOCATION_TSV"
# =============================================================================


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a TSV while requiring one unique, nonblank header."""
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
    """Count data rows without loading a large TSV into memory."""
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _ in handle)


def resolve_gencode_gtf() -> Path:
    """Validate the pinned GRCh38/GENCODE v49 bundle and return its GTF."""
    root = Path(os.environ.get(REFERENCE_ROOT_ENV, str(REFERENCE_ROOT_DEFAULT)))
    root = root.expanduser()
    genome_fasta = root / GENOME_FASTA_NAME
    gtf_path = root / GENCODE_GTF_NAME
    required = (
        genome_fasta,
        gtf_path,
        root / TRANSCRIPT_FASTA_NAME,
        root / PROTEIN_FASTA_NAME,
    )
    missing = [path for path in required if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise FileNotFoundError(
            "Incomplete GRCh38.p14/GENCODE v49 Fusion reference bundle: "
            + ", ".join(str(path) for path in missing)
        )
    with genome_fasta.open("r", encoding="ascii") as handle:
        first_header = handle.readline().strip()
    if not first_header.startswith(">chr"):
        raise ValueError(
            f"Fusion GRCh38 reference does not use expected chr contigs: {first_header[:80]}"
        )
    first_gtf_record = ""
    with gtf_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line and not line.startswith("#"):
                first_gtf_record = line.rstrip("\n")
                break
    if len(first_gtf_record.split("\t")) != 9:
        raise ValueError(f"Malformed GENCODE v49 GTF: {gtf_path}")
    return gtf_path


def resolve_localization_file() -> Path:
    """Resolve the frozen reviewed-human localization table."""
    path = Path(os.environ.get(LOCALIZATION_ENV, str(LOCALIZATION_DEFAULT)))
    path = path.expanduser()
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing runtime file for {LOCALIZATION_ENV}: {path}")
    return path


def parse_gtf_attributes(text: str) -> dict[str, list[str]]:
    """Parse repeated GTF attributes without discarding multiple tags."""
    attributes: dict[str, list[str]] = {}
    for match in re.finditer(r'([^;\s]+)\s+"([^"]*)"\s*;', text):
        attributes.setdefault(match.group(1), []).append(match.group(2))
    return attributes


def first(attributes: dict[str, list[str]], key: str) -> str:
    """Return the first value for one GTF attribute."""
    values = attributes.get(key, [])
    return values[0] if values else ""


def load_transcript_registry(gtf_path: Path) -> dict[str, dict[str, object]]:
    """Stream GENCODE once and retain transcript identity metadata."""
    gtf_path = Path(gtf_path)
    if not gtf_path.is_file():
        raise FileNotFoundError(f"Missing GENCODE GTF: {gtf_path}")
    metadata: dict[str, dict[str, object]] = {}
    with gtf_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] not in {"transcript", "exon", "CDS"}:
                continue
            attributes = parse_gtf_attributes(fields[8])
            transcript = first(attributes, "transcript_id")
            if not transcript:
                continue
            base = transcript.split(".", 1)[0]
            record = metadata.setdefault(
                base,
                {
                    "transcript_id": transcript,
                    "transcript_symbol": first(attributes, "transcript_name"),
                    "gene_id": first(attributes, "gene_id"),
                    "gene_symbol": first(attributes, "gene_name").upper(),
                    "transcript_type": first(attributes, "transcript_type")
                    or first(attributes, "transcript_biotype"),
                    "tags": set(attributes.get("tag", [])),
                    "cds_length": 0,
                    "transcript_length": 0,
                },
            )
            if fields[2] == "transcript":
                record["transcript_id"] = transcript
                record["transcript_symbol"] = first(attributes, "transcript_name")
                record["gene_id"] = first(attributes, "gene_id")
                record["gene_symbol"] = first(attributes, "gene_name").upper()
                record["transcript_type"] = first(attributes, "transcript_type") or first(
                    attributes, "transcript_biotype"
                )
                record["tags"].update(attributes.get("tag", []))
            length = int(fields[4]) - int(fields[3]) + 1
            if fields[2] == "CDS":
                record["cds_length"] = int(record["cds_length"]) + length
            elif fields[2] == "exon":
                record["transcript_length"] = int(record["transcript_length"]) + length

    registry: dict[str, dict[str, object]] = {}
    for base, row in metadata.items():
        transcript = str(row["transcript_id"])
        if not transcript.startswith("ENST"):
            continue
        registry[base] = {
            "transcript_id": transcript,
            "transcript_id_base": base,
            "transcript_symbol": str(row["transcript_symbol"]),
            "gene_id": str(row["gene_id"]),
            "gene_symbol": str(row["gene_symbol"]),
            "transcript_type": str(row["transcript_type"]),
            "tags": tuple(sorted(str(tag) for tag in row["tags"])),
            "cds_length": int(row["cds_length"]),
            "transcript_length": int(row["transcript_length"]),
        }
    if not registry:
        raise ValueError(f"No ENST transcript records loaded from {gtf_path}")
    return registry


def validate_s0_completion(stage_root: Path, project_root: Path) -> dict[str, object]:
    """Admit sealed S0 artifacts without content-hash verification."""
    stage_root = Path(stage_root)
    project_root = Path(project_root).resolve()
    if (stage_root / ".running").exists() or (stage_root / ".failed").exists():
        raise RuntimeError(f"Upstream stage is incomplete or failed: {stage_root}")
    done_path = stage_root / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing upstream completion seal: {done_path}")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if payload.get("status") != "complete" or payload.get("blocking_qc_status") != "pass":
        raise ValueError(f"Invalid upstream completion seal: {done_path}")

    manifest_path = stage_root / "logs" / "05_output_manifest.tsv"
    manifest = read_tsv(manifest_path)
    required = {
        "run_id",
        "source_id",
        "stage_id",
        "artifact_id",
        "artifact_path",
        "file_size_bytes",
        "row_count",
    }
    missing = sorted(required - set(manifest[0] if manifest else ()))
    if missing or not manifest:
        raise ValueError(
            f"S0 output manifest is empty or missing columns {missing}: {manifest_path}"
        )
    seen: set[tuple[str, str, str, str]] = set()
    for row_number, row in enumerate(manifest, start=2):
        key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen:
            raise ValueError(
                f"Blank or duplicate S0 output-manifest key at row {row_number}: {key}"
            )
        seen.add(key)
        declared = Path(str(row["artifact_path"]).strip())
        resolved = (
            declared.resolve() if declared.is_absolute() else (project_root / declared).resolve()
        )
        if resolved != project_root and project_root not in resolved.parents:
            raise ValueError(
                f"S0 output artifact escapes project root at row {row_number}: {declared}"
            )
        if not resolved.is_file():
            raise FileNotFoundError(
                f"S0 output artifact is missing at row {row_number}: {resolved}"
            )
        observed_size = str(resolved.stat().st_size)
        observed_rows = str(count_tsv_rows(resolved)) if resolved.suffix == ".tsv" else ""
        if str(row["file_size_bytes"]).strip() != observed_size:
            raise ValueError(f"S0 output artifact size differs from manifest: {resolved}")
        if str(row["row_count"]).strip() != observed_rows:
            raise ValueError(f"S0 output artifact row count differs from manifest: {resolved}")
    return payload
