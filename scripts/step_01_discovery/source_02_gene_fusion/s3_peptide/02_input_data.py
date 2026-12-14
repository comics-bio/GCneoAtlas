# Biological logic | Gene fusions | S3 Peptide generation
# Read the completed fusion contexts and verify that coding nucleotides translate to
# the recorded protein.
# Check that the nucleotide junction corresponds to the correct amino acid boundary
# or junction codon.
# An inconsistent coordinate would misclassify every derived window.

"""Read and validate the declared Fusion S3 inputs.

Input grain:
- one S2 row per translated paired-transcript Fusion context;
- one context-source row per caller source record supporting that context.

Upstream admission uses completion state, artifact paths, file sizes and TSV
row counts. Content hashes are deliberately neither calculated nor validated.
"""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

from Bio.Seq import Seq

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
ALLOWED_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
# ``N`` is retained because GENCODE/Arriba caller contexts can contain an
# IUPAC-ambiguous codon such as GCN that Biopython still resolves to one amino
# acid. Exact whole-context translation below remains mandatory.
ALLOWED_CODING_NUCLEOTIDES = frozenset("ACGTN")
# =============================================================================

CONTEXT_KEY_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
)
CONTEXT_LINEAGE_COLUMNS = CONTEXT_KEY_COLUMNS + ("junction_offset_nt_0based",)
CONTEXT_REQUIRED_COLUMNS = frozenset(
    {
        *CONTEXT_LINEAGE_COLUMNS,
        "gene_symbol",
        "gene_symbol_5prime",
        "gene_symbol_3prime",
        "junction_left_aa_count",
        "junction_codon_aa_1based",
        "altered_sequence",
        "altered_coding_sequence",
        "context_qc_status",
        "source_record_count",
    }
)
SOURCE_MAP_REQUIRED_COLUMNS = frozenset(
    {
        *CONTEXT_LINEAGE_COLUMNS,
        "source_record_locator",
        "cohort_id",
        "patient_id",
        "sample_id",
    }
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


def require_columns(
    rows: list[dict[str, str]],
    required: set[str] | frozenset[str],
    label: str,
) -> None:
    """Fail clearly when a declared biological table lacks required fields."""
    observed = set(rows[0]) if rows else set()
    missing = sorted(set(required) - observed)
    if missing:
        raise ValueError(f"{label} missing columns: {missing}")


def validate_s2_completion(
    stage_root: Path,
    project_root: Path,
    required_artifacts: dict[str, Path],
) -> dict[str, object]:
    """Admit the sealed S2 bundle without content-hash verification."""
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
        or payload.get("stage_id") != "S2"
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
            f"S2 output manifest is empty or missing columns {missing_columns}: {manifest_path}"
        )

    by_artifact: dict[str, dict[str, str]] = {}
    seen_keys: set[tuple[str, str, str, str]] = set()
    for row_number, row in enumerate(manifest, start=2):
        key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen_keys:
            raise ValueError(
                f"Blank or duplicate S2 output-manifest key at row {row_number}: {key}"
            )
        if key[0] != str(payload["run_id"]).strip() or key[1] != SOURCE_ID or key[2] != "S2":
            raise ValueError(
                f"S2 output-manifest stage identity mismatch at row {row_number}: {key}"
            )
        seen_keys.add(key)
        artifact_id = key[-1]
        if artifact_id in by_artifact:
            raise ValueError(f"Duplicate S2 artifact_id: {artifact_id}")
        by_artifact[artifact_id] = row

        declared = Path(str(row["artifact_path"]).strip())
        resolved = (
            declared.resolve() if declared.is_absolute() else (project_root / declared).resolve()
        )
        if resolved != project_root and project_root not in resolved.parents:
            raise ValueError(
                f"S2 output artifact escapes project root at row {row_number}: {declared}"
            )
        if not resolved.is_file():
            raise FileNotFoundError(
                f"S2 output artifact is missing at row {row_number}: {resolved}"
            )
        observed_size = str(resolved.stat().st_size)
        observed_rows = str(count_tsv_rows(resolved)) if resolved.suffix == ".tsv" else ""
        if str(row["file_size_bytes"]).strip() != observed_size:
            raise ValueError(f"S2 output artifact size differs from manifest: {resolved}")
        if str(row["row_count"]).strip() != observed_rows:
            raise ValueError(f"S2 output artifact row count differs from manifest: {resolved}")

    missing_artifacts = sorted(set(required_artifacts) - set(by_artifact))
    if missing_artifacts:
        raise ValueError(f"S2 output manifest lacks required artifacts: {missing_artifacts}")
    for artifact_id, expected_path in required_artifacts.items():
        declared = Path(str(by_artifact[artifact_id]["artifact_path"]).strip())
        resolved = (
            declared.resolve() if declared.is_absolute() else (project_root / declared).resolve()
        )
        if resolved != Path(expected_path).resolve():
            raise ValueError(
                "S2 required artifact path differs from the S3 input contract: "
                f"{artifact_id};declared={resolved};"
                f"expected={Path(expected_path).resolve()}"
            )
    return payload


def _context_key(row: dict[str, str]) -> tuple[str, ...]:
    return tuple(str(row[field]).strip() for field in CONTEXT_KEY_COLUMNS)


def _validate_context_sequence(context: dict[str, str]) -> None:
    """Validate the complete translated context before slicing peptides."""
    event_id = str(context["event_id"]).strip()
    if str(context["source_id"]).strip() != SOURCE_ID:
        raise ValueError(f"Non-Fusion S2 context in Fusion S3: {event_id}")
    if str(context["context_qc_status"]).strip() != "pass":
        raise ValueError(f"Non-passing Fusion S2 context admitted to S3: {event_id}")

    protein = str(context["altered_sequence"]).strip().upper()
    coding_nt = str(context["altered_coding_sequence"]).strip().upper()
    invalid_aa = sorted(set(protein) - ALLOWED_AMINO_ACIDS)
    invalid_nt = sorted(set(coding_nt) - ALLOWED_CODING_NUCLEOTIDES)
    if not protein or invalid_aa:
        raise ValueError(
            f"Invalid Fusion altered amino-acid sequence: {event_id};invalid={invalid_aa}"
        )
    if not coding_nt or invalid_nt:
        raise ValueError(f"Invalid Fusion altered coding sequence: {event_id};invalid={invalid_nt}")
    if len(coding_nt) != len(protein) * 3:
        raise ValueError(f"Fusion altered AA/coding-NT length mismatch: {event_id}")
    if str(Seq(coding_nt).translate()) != protein:
        raise ValueError(f"Fusion altered AA/coding-NT translation mismatch: {event_id}")

    try:
        frame = int(context["reading_frame"])
        orf_start = int(context["orf_start_aa_1based"])
        orf_end = int(context["orf_end_aa_1based"])
        junction_nt0 = int(context["junction_offset_nt_0based"])
        left_count = int(context["junction_left_aa_count"])
    except ValueError as error:
        raise ValueError(f"Non-integer Fusion context coordinate: {event_id}") from error
    if frame not in (0, 1, 2):
        raise ValueError(f"Invalid Fusion reading frame: {event_id};frame={frame}")
    if orf_start < 1 or orf_end < orf_start:
        raise ValueError(f"Invalid Fusion ORF interval: {event_id}")
    if orf_end - orf_start + 1 != len(protein):
        raise ValueError(f"Fusion ORF/protein length mismatch: {event_id}")
    if not 0 < junction_nt0 < len(coding_nt):
        raise ValueError(f"Fusion junction lies outside translated context: {event_id}")

    expected_left_count = junction_nt0 // 3
    if left_count != expected_left_count:
        raise ValueError(f"Fusion junction AA/NT coordinates disagree: {event_id}")
    codon_text = str(context["junction_codon_aa_1based"]).strip()
    if junction_nt0 % 3 == 0:
        if codon_text != "not_applicable":
            raise ValueError(f"Fusion junction AA/NT coordinates disagree: {event_id}")
    else:
        try:
            codon_aa_1based = int(codon_text)
        except ValueError as error:
            raise ValueError(f"Fusion junction AA/NT coordinates disagree: {event_id}") from error
        if codon_aa_1based != expected_left_count + 1:
            raise ValueError(f"Fusion junction AA/NT coordinates disagree: {event_id}")


def validate_context_lineage(
    contexts: list[dict[str, str]],
    source_map: list[dict[str, str]],
) -> tuple[
    dict[tuple[str, ...], dict[str, str]],
    dict[tuple[str, ...], set[tuple[str, str, str]]],
]:
    """Validate S2 contexts and their explicit source-record relations."""
    require_columns(contexts, CONTEXT_REQUIRED_COLUMNS, "Fusion S2 context master")
    require_columns(
        source_map,
        SOURCE_MAP_REQUIRED_COLUMNS,
        "Fusion S2 context-source map",
    )
    context_index: dict[tuple[str, ...], dict[str, str]] = {}
    for context in contexts:
        key = _context_key(context)
        if any(not value for value in key) or key in context_index:
            raise ValueError(f"Blank or duplicate Fusion S2 context key: {key}")
        _validate_context_sequence(context)
        context_index[key] = context

    source_records_by_context: dict[tuple[str, ...], set[tuple[str, str, str]]] = defaultdict(set)
    seen_relations: set[tuple[str, ...]] = set()
    source_record_context: dict[tuple[str, str, str], tuple[str, ...]] = {}
    source_record_patient: dict[tuple[str, str, str], str] = {}
    for relation in source_map:
        key = _context_key(relation)
        context = context_index.get(key)
        if context is None:
            raise ValueError(f"Fusion context-source relation lacks S2 parent: {key}")
        if str(relation["source_id"]).strip() != SOURCE_ID:
            raise ValueError(f"Non-Fusion context-source relation: {key}")
        if (
            str(relation["junction_offset_nt_0based"]).strip()
            != str(context["junction_offset_nt_0based"]).strip()
        ):
            raise ValueError(f"Fusion context-source junction offset mismatch: {key}")

        cohort_id = str(relation["cohort_id"]).strip()
        patient_id = str(relation["patient_id"]).strip()
        sample_id = str(relation["sample_id"]).strip()
        locator = str(relation["source_record_locator"]).strip()
        if not all((cohort_id, patient_id, sample_id, locator)):
            raise ValueError(f"Blank Fusion source-record lineage: {key}")
        source_record = (cohort_id, sample_id, locator)
        relation_key = (*key, str(relation["junction_offset_nt_0based"]), *source_record)
        if relation_key in seen_relations:
            raise ValueError(f"Duplicate Fusion context-source relation: {relation_key}")
        seen_relations.add(relation_key)

        prior_context = source_record_context.setdefault(source_record, key)
        if prior_context != key:
            raise ValueError(f"Fusion source record maps to conflicting contexts: {source_record}")
        prior_patient = source_record_patient.setdefault(source_record, patient_id)
        if prior_patient != patient_id:
            raise ValueError(f"Fusion source record maps to conflicting patients: {source_record}")
        source_records_by_context[key].add(source_record)

    for key, context in context_index.items():
        try:
            expected = int(context["source_record_count"])
        except ValueError as error:
            raise ValueError(f"Non-integer Fusion context source-record count: {key}") from error
        observed = len(source_records_by_context.get(key, set()))
        if expected <= 0 or observed != expected:
            raise ValueError(
                "Fusion context source-record count mismatch: "
                f"{key};observed={observed};expected={expected}"
            )
    return context_index, source_records_by_context
