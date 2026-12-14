# Biological logic | Tumor-associated isoforms | S3 Peptide generation
# Verify that the context and exclusion evidence comes from a completed S2 analysis with the
# expected source-transcript assignments.
# Reject missing or inconsistent upstream artifacts before any native protein is
# sliced into peptide windows.

"""Admit a completed TAA S2 generation without content hashing."""

from __future__ import annotations

import csv
import json
from pathlib import Path

EXPECTED_STAGE_ID = "TAA_S2_sequence_context"
EXPECTED_MASTER_ARTIFACT = "sequence_context_master"
EXPECTED_MASTER_FILENAME = "01_sequence_context_master.tsv"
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
CONTEXT_REQUIRED_COLUMNS = {
    "source_id",
    "event_id",
    "transcript_id",
    "transcript_symbol",
    "gene_id",
    "gene_symbol",
    "protein_id",
    "chromosome",
    "strand",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "isoform_cds_nt",
    "isoform_protein_sequence",
    "cds_length_nt",
    "cds_segment_count",
    "gtf_tags",
    "partial_cds_flags",
    "cds_completeness_status",
    "gtf_cds_intervals_1based_closed",
    "genome_fetch_intervals_0based_half_open",
    "gtf_phase_audit",
    "coordinate_rule",
    "coordinate_system",
    "transcript_round_trip_status",
    "cds_round_trip_status",
    "transcript_selection",
    "sequence_reconstruction_status",
    "reference_annotation_version",
    "sequence_sha256",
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


def _resolve_artifact_path(project_root: Path, mainline_root: Path, declared_path: str) -> Path:
    declared = Path(declared_path.strip())
    if declared.is_absolute():
        candidates = [declared.resolve()]
    else:
        candidates = [(Path(project_root).resolve() / declared).resolve()]
        formal_prefix = Path("02_publication_mainline") / "05_TAA"
        try:
            mainline_relative = declared.relative_to(formal_prefix)
        except ValueError:
            mainline_relative = None
        if mainline_relative is not None:
            candidates.append((Path(mainline_root) / mainline_relative).resolve())
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def require_completed_stage(project_root: Path, stage_root: Path) -> dict[str, object]:
    """Require complete/pass S2 and verify its artifact manifest structurally."""
    project = Path(project_root).resolve()
    stage = Path(stage_root).resolve()
    mainline = stage.parents[1].resolve()
    if (stage / ".running").exists() or (stage / ".failed").exists():
        raise RuntimeError(f"Upstream TAA stage is incomplete or failed: {stage}")
    done_path = stage / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing upstream TAA completion seal: {done_path}")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    expected_run_id = str(payload.get("run_id", "")).strip()
    if (
        not expected_run_id
        or payload.get("stage_id") != EXPECTED_STAGE_ID
        or payload.get("status") != "complete"
        or payload.get("blocking_qc_status") != "pass"
    ):
        raise ValueError(f"Invalid upstream TAA S2 completion seal: {done_path}")

    manifest_path = stage / "logs" / "05_output_manifest.tsv"
    if not manifest_path.is_file() or manifest_path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing upstream TAA S2 output manifest: {manifest_path}")
    with manifest_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = sorted(MANIFEST_REQUIRED_COLUMNS - set(reader.fieldnames or ()))
        if missing:
            raise ValueError(f"S2 output manifest missing columns {missing}: {manifest_path}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"S2 output manifest has no artifact rows: {manifest_path}")

    seen: set[tuple[str, str, str, str]] = set()
    resolved_by_artifact: dict[str, Path] = {}
    for row_number, row in enumerate(rows, start=2):
        key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen:
            raise ValueError(f"Blank or duplicate S2 manifest key at row {row_number}: {key}")
        if key[0] != expected_run_id or key[1] != "TAA" or key[2] != EXPECTED_STAGE_ID:
            raise ValueError(
                f"S2 manifest identity differs from completion seal at row {row_number}"
            )
        seen.add(key)
        resolved = _resolve_artifact_path(project, mainline, row["artifact_path"])
        within_project = resolved == project or project in resolved.parents
        within_mainline = resolved == mainline or mainline in resolved.parents
        if not within_project and not within_mainline:
            raise ValueError(
                f"S2 output artifact escapes project/mainline root at row {row_number}"
            )
        if not resolved.is_file() and not resolved.is_dir():
            raise FileNotFoundError(f"S2 output artifact is missing: {resolved}")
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
                f"S2 artifact differs from manifest: {resolved};fields={','.join(drift)}"
            )
        resolved_by_artifact[key[3]] = resolved

    expected_master = (stage / EXPECTED_MASTER_FILENAME).resolve()
    if resolved_by_artifact.get(EXPECTED_MASTER_ARTIFACT) != expected_master:
        raise ValueError(
            "S2 output manifest does not identify the canonical sequence-context master"
        )
    return payload


def validate_context_table_shape(rows: list[dict[str, str]]) -> None:
    """Require the complete S2 interface before biological admission."""
    if not rows:
        raise ValueError("TAA S3 received an empty S2 sequence-context master")
    observed = set(rows[0])
    missing = sorted(CONTEXT_REQUIRED_COLUMNS - observed)
    if missing:
        raise ValueError(f"TAA S2 context master missing columns: {missing}")
    for row_number, row in enumerate(rows, start=2):
        if set(row) != observed:
            raise ValueError(f"TAA S2 context row has inconsistent columns at row {row_number}")
