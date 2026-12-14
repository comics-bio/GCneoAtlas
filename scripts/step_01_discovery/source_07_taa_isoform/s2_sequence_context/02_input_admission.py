# Biological logic | Tumor-associated isoforms | S2 Sequence reconstruction
# Verify the S1 source–comparator relationships and resolve the matching v49 genomic, transcript,
# CDS and protein FASTA records plus the GTF.
# The same versioned transcript must support the reconstruction across these resources.

"""Admit sealed TAA S1 relations and registered GENCODE v49 resources."""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path
from typing import Mapping

SOURCE_CONTRACT_HEADER = (
    "resource_id",
    "resource_type",
    "annotation_release",
    "remote_path",
    "expected_sha256",
    "sha256_policy",
    "read_policy",
    "purpose",
)
MANIFEST_REQUIRED_COLUMNS = {
    "run_id",
    "source_id",
    "stage_id",
    "artifact_id",
    "artifact_path",
    "file_size_bytes",
    "row_count",
    "sha256",
}
EVENT_TRANSCRIPT_REQUIRED_COLUMNS = {
    "source_id",
    "event_id",
    "event_key_version",
    "transcript_id",
    "transcript_id_base",
    "transcript_symbol",
    "gene_id",
    "gene_symbol",
    "protein_id",
    "strand",
    "transcript_selection",
    "reference_annotation_version",
}
RESOURCE_SPECS = {
    "gencode_v49_gtf": (
        "TAA_GENCODE_GTF",
        "gene_annotation",
        "GENCODE_v49",
    ),
    "gencode_v49_transcript_fasta": (
        "TAA_GENCODE_TRANSCRIPT_FASTA",
        "transcript_fasta",
        "GENCODE_v49",
    ),
    "gencode_v49_cds_fasta": (
        "TAA_GENCODE_CDS_FASTA",
        "cds_fasta",
        "GENCODE_v49",
    ),
    "gencode_v49_protein_fasta": (
        "TAA_GENCODE_PROTEIN_FASTA",
        "protein_fasta",
        "GENCODE_v49",
    ),
    "gencode_v49_genome_fasta": (
        "TAA_GENCODE_GENOME_FASTA",
        "genome_fasta",
        "GRCh38_GENCODE_v49",
    ),
}


def _count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _line in handle)


def _directory_metrics(path: Path) -> tuple[int, int]:
    files = [item for item in Path(path).rglob("*") if item.is_file()]
    if not files:
        raise ValueError(f"Declared artifact directory is empty: {path}")
    return len(files), sum(item.stat().st_size for item in files)


def require_completed_stage(project_root: Path, stage_root: Path) -> dict[str, object]:
    """Require complete/pass S1 and verify declared artifacts structurally."""
    project = Path(project_root).resolve()
    stage = Path(stage_root)
    mainline = stage.parents[1].resolve()
    if (stage / ".running").exists() or (stage / ".failed").exists():
        raise RuntimeError(f"Upstream TAA stage is incomplete or failed: {stage}")
    done_path = stage / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing upstream TAA completion seal: {done_path}")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if payload.get("status") != "complete" or payload.get("blocking_qc_status") != "pass":
        raise ValueError(f"Invalid upstream TAA completion seal: {done_path}")

    manifest = stage / "logs" / "05_output_manifest.tsv"
    if not manifest.is_file() or manifest.stat().st_size == 0:
        raise FileNotFoundError(f"Missing upstream TAA output manifest: {manifest}")
    with manifest.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = sorted(MANIFEST_REQUIRED_COLUMNS - set(reader.fieldnames or ()))
        if missing:
            raise ValueError(f"S1 output manifest missing columns {missing}: {manifest}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"S1 output manifest has no artifact rows: {manifest}")

    seen: set[tuple[str, str, str, str]] = set()
    expected_run_id = str(payload.get("run_id", ""))
    for row_number, row in enumerate(rows, start=2):
        key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen:
            raise ValueError(
                f"Blank or duplicate S1 manifest key at {manifest}:{row_number}: {key}"
            )
        if key[0] != expected_run_id or key[1] != "TAA" or key[2] != "TAA_S1_event_transcript":
            raise ValueError(
                f"S1 manifest identity differs from completion seal at row {row_number}"
            )
        seen.add(key)
        declared = Path(str(row["artifact_path"]).strip())
        resolved = declared.resolve() if declared.is_absolute() else (project / declared).resolve()
        within_project = resolved == project or project in resolved.parents
        within_mainline = resolved == mainline or mainline in resolved.parents
        if not within_project and not within_mainline:
            raise ValueError(
                f"S1 output artifact escapes project/mainline root at row {row_number}"
            )
        if not resolved.is_file() and not resolved.is_dir():
            raise FileNotFoundError(f"S1 output artifact is missing: {resolved}")
        if resolved.is_dir():
            file_count, observed_size = _directory_metrics(resolved)
            observed_rows = f"directory_files={file_count}"
        else:
            observed_size = resolved.stat().st_size
            observed_rows = str(_count_tsv_rows(resolved)) if resolved.suffix == ".tsv" else ""
        drift = []
        if str(row["file_size_bytes"]).strip() != str(observed_size):
            drift.append("file_size_bytes")
        if str(row["row_count"]).strip() != observed_rows:
            drift.append("row_count")
        if drift:
            raise ValueError(
                f"S1 artifact differs from manifest: {resolved};fields={','.join(drift)}"
            )

    artifact_ids = {row["artifact_id"] for row in rows}
    required_artifact_ids = {
        "event_transcript_master",
        "event_subcellular_location",
    }
    missing_artifacts = sorted(required_artifact_ids - artifact_ids)
    if missing_artifacts:
        raise ValueError(f"S1 output manifest lacks required artifacts: {missing_artifacts}")
    return payload


def resolve_gencode_resources(project_root: Path) -> dict[str, Path]:
    """Read the annotated reference sequences with their native resource identifiers."""
    paths = {
        "gencode_v49_gtf": "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.primary_assembly.annotation.gtf",
        "gencode_v49_transcript_fasta": "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.transcripts.fa",
        "gencode_v49_cds_fasta": "02_publication_mainline/05_TAA/01_input/gencode_v49_transcript_cds.fa",
        "gencode_v49_protein_fasta": "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.pc_translations.fa",
        "gencode_v49_genome_fasta": "/opt/gcneo/data/refdata/gencode_ref_v49/GRCh38.primary_assembly.genome.fa",
    }
    resources = {}
    for resource_id, (environment_name, _, _) in RESOURCE_SPECS.items():
        resource_path = project_root / Path(os.environ.get(environment_name, paths[resource_id]))
        if not resource_path.is_file() or not resource_path.stat().st_size:
            raise FileNotFoundError(f"Missing {resource_id}: {resource_path}")
        resources[resource_id] = resource_path
    genome_index = Path(str(resources["gencode_v49_genome_fasta"]) + ".fai")
    if genome_index.is_symlink() or not genome_index.is_file() or genome_index.stat().st_size == 0:
        raise FileNotFoundError(f"Missing regular GENCODE genome FASTA index: {genome_index}")
    resources["gencode_v49_genome_fasta_index"] = genome_index
    return resources


def validate_event_transcript_rows(
    rows: list[dict[str, str]], registry: Mapping[str, object]
) -> None:
    """Protect S1 event/transcript/gene identities before sequence reconstruction."""
    if not rows:
        raise ValueError("TAA S1 event-transcript master is empty")
    missing = sorted(EVENT_TRANSCRIPT_REQUIRED_COLUMNS - set(rows[0]))
    if missing:
        raise ValueError(f"TAA S1 event-transcript master missing columns: {missing}")

    seen: set[tuple[str, str, str]] = set()
    source_by_event: dict[str, dict[str, str]] = {}
    for row_number, row in enumerate(rows, start=2):
        key = (row["source_id"], row["event_id"], row["transcript_id"])
        if any(not value.strip() for value in key) or key in seen:
            raise ValueError(f"Blank or duplicate S1 relation at line {row_number}: {key}")
        seen.add(key)
        if row["source_id"] != "TAA":
            raise ValueError(f"Non-TAA S1 relation at line {row_number}")
        if row["reference_annotation_version"] != "GENCODE_v49":
            raise ValueError(f"S1 annotation release mismatch at line {row_number}")
        role = row["transcript_selection"]
        if role not in {"source_transcript", "same_gene_isoform_comparator"}:
            raise ValueError(f"Invalid S1 transcript role at line {row_number}: {role}")
        metadata = registry.get(row["transcript_id"])
        if metadata is None:
            raise ValueError(
                f"Exact versioned S1 transcript is absent from GENCODE v49: {row['transcript_id']}"
            )
        expected = {
            "transcript_id_base": getattr(metadata, "transcript_id_base"),
            "transcript_symbol": getattr(metadata, "transcript_symbol"),
            "gene_id": getattr(metadata, "gene_id"),
            "gene_symbol": getattr(metadata, "gene_symbol"),
            "protein_id": getattr(metadata, "protein_id"),
            "strand": getattr(metadata, "strand"),
        }
        mismatches = {
            field: (row[field], value) for field, value in expected.items() if row[field] != value
        }
        if mismatches:
            raise ValueError(
                f"S1 relation differs from same-release GENCODE at line {row_number}: {mismatches}"
            )
        if role == "source_transcript":
            if row["event_id"] != row["transcript_symbol"]:
                raise ValueError(
                    f"TAA event_id is not the source transcript symbol at line {row_number}"
                )
            if row["event_id"] in source_by_event:
                raise ValueError(f"TAA event has multiple source transcripts: {row['event_id']}")
            source_by_event[row["event_id"]] = row

    event_ids = {row["event_id"] for row in rows}
    if set(source_by_event) != event_ids:
        missing_sources = sorted(event_ids - set(source_by_event))
        raise ValueError(f"TAA events lack one source transcript: {missing_sources}")
    for row_number, row in enumerate(rows, start=2):
        source = source_by_event[row["event_id"]]
        if row["gene_id"] != source["gene_id"]:
            raise ValueError(f"Same-event comparator crosses GENCODE gene at line {row_number}")
