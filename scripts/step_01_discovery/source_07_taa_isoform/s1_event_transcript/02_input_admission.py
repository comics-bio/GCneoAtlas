# Biological logic | Tumor-associated isoforms | S1 Event and transcript interpretation
# Verify completion of the S0 expression analysis and admit the corresponding transcript event
# and localization inputs.
# Preserve the versioned transcript identity when matching GENCODE.
# A mismatched event or gene cannot be rescued by a convenient related isoform.

"""Admit TAA S0 and the registered GENCODE and localization resources."""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path


GENCODE_GTF_DEFAULT = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.primary_assembly.annotation.gtf"
)
SUBCELLULAR_LOCATION_DEFAULT = Path(
    "/opt/gcneo/data/refdata/Uniprot/uniprotkb_human_reviewed_subcellular_location.tsv"
)


MEMBERSHIP_REQUIRED_COLUMNS = {
    "source_id",
    "event_id",
    "transcript_id",
    "transcript_symbol",
    "gene_id",
    "gene_symbol",
    "frequency_gate_status",
}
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
    """Require a complete S0 and verify its declared artifacts structurally."""
    project = Path(project_root).resolve()
    stage = Path(stage_root)
    mainline = stage.parents[1].resolve()
    if (stage / ".running").exists() or (stage / ".failed").exists():
        raise RuntimeError(f"Upstream TAA stage is incomplete or failed: {stage}")
    done = stage / ".done"
    if not done.is_file():
        raise FileNotFoundError(f"Missing upstream TAA completion seal: {done}")
    payload = json.loads(done.read_text(encoding="utf-8"))
    if payload.get("status") != "complete" or payload.get("blocking_qc_status") != "pass":
        raise ValueError(f"Invalid upstream TAA completion seal: {done}")

    manifest = stage / "logs" / "05_output_manifest.tsv"
    if not manifest.is_file() or manifest.stat().st_size == 0:
        raise FileNotFoundError(f"Missing upstream TAA output manifest: {manifest}")
    with manifest.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = sorted(MANIFEST_REQUIRED_COLUMNS - set(reader.fieldnames or ()))
        if missing:
            raise ValueError(f"S0 output manifest missing columns {missing}: {manifest}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"S0 output manifest has no artifact rows: {manifest}")

    seen: set[tuple[str, str, str, str]] = set()
    for row_number, row in enumerate(rows, start=2):
        key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen:
            raise ValueError(
                f"Blank or duplicate S0 manifest key at {manifest}:{row_number}: {key}"
            )
        seen.add(key)
        declared = Path(str(row["artifact_path"]).strip())
        resolved = declared.resolve() if declared.is_absolute() else (project / declared).resolve()
        within_project = resolved == project or project in resolved.parents
        within_mainline = resolved == mainline or mainline in resolved.parents
        if not within_project and not within_mainline:
            raise ValueError(f"S0 output artifact escapes project root at {manifest}:{row_number}")
        if not resolved.is_file() and not resolved.is_dir():
            raise FileNotFoundError(
                f"S0 output artifact is missing at {manifest}:{row_number}: {resolved}"
            )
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
                f"S0 output artifact differs from manifest at {manifest}:{row_number}: "
                f"{resolved};fields={','.join(drift)}"
            )
    return payload


def resolve_gencode_gtf() -> Path:
    """Resolve the explicit GENCODE v49 GTF parameter without registry loading."""
    gtf = Path(os.environ.get("TAA_GENCODE_GTF", str(GENCODE_GTF_DEFAULT)))
    if gtf.is_symlink() or not gtf.is_file() or gtf.stat().st_size == 0:
        raise FileNotFoundError(f"Missing regular GENCODE v49 GTF: {gtf}")
    return gtf


def resolve_subcellular_location() -> Path:
    """Resolve the explicit S1 localization parameter without registry loading."""
    resource = Path(
        os.environ.get("TAA_SUBCELLULAR_LOCATION_TSV", str(SUBCELLULAR_LOCATION_DEFAULT))
    )
    if resource.is_symlink() or not resource.is_file() or resource.stat().st_size == 0:
        raise FileNotFoundError(f"Missing regular TAA subcellular-location TSV: {resource}")
    return resource


def admitted_membership(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Return S0-included transcript events after explicit grain checks."""
    if not rows:
        raise ValueError("TAA S0 membership is empty")
    missing = sorted(MEMBERSHIP_REQUIRED_COLUMNS - set(rows[0]))
    if missing:
        raise ValueError(f"TAA S0 membership missing columns: {missing}")
    allowed_statuses = {"included", "excluded"}
    event_keys: set[tuple[str, str]] = set()
    transcript_keys: set[tuple[str, str]] = set()
    admitted: list[dict[str, str]] = []
    for row_number, row in enumerate(rows, start=2):
        if row["source_id"] != "TAA":
            raise ValueError(f"Non-TAA S0 membership row at line {row_number}")
        if row["frequency_gate_status"] not in allowed_statuses:
            raise ValueError(
                f"Invalid S0 membership status at line {row_number}: {row['frequency_gate_status']}"
            )
        event_key = (row["source_id"], row["event_id"])
        transcript_key = (row["source_id"], row["transcript_id"])
        if any(
            not value.strip()
            for value in (*event_key, row["transcript_id"], row["transcript_symbol"])
        ):
            raise ValueError(f"Blank S0 event identity at line {row_number}")
        if event_key in event_keys:
            raise ValueError(f"Duplicate S0 event key at line {row_number}: {event_key}")
        if transcript_key in transcript_keys:
            raise ValueError(f"One versioned transcript maps to multiple S0 rows: {transcript_key}")
        event_keys.add(event_key)
        transcript_keys.add(transcript_key)
        if row["frequency_gate_status"] == "included":
            admitted.append(row)
    if not admitted:
        raise ValueError("TAA S0 admitted no events for S1")
    return admitted
