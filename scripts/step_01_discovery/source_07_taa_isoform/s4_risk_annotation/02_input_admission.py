# Biological logic | Tumor-associated isoforms | S4 Reference and risk assessment
# Follow each S3 occurrence through the S2 coding context and S1 transcript role to the original
# S0 expression and GTEx decision.
# Require the exact source keys and consistent reference identity.
# A comparator transcript cannot be relabeled as a candidate by this join.

"""Admit sealed TAA S0-S3 tables and verify their biological lineage."""

from __future__ import annotations

import csv
import json
import math
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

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

STAGE_INPUTS = (
    {
        "directory": "00_event_frequency",
        "stage_id": "TAA_S0_event_frequency",
        "artifact_id": "membership",
        "filename": "02_event_membership.tsv",
        "contract_id": "common_event_membership",
    },
    {
        "directory": "01_event_transcript",
        "stage_id": "TAA_S1_event_transcript",
        "artifact_id": "event_transcript_master",
        "filename": "01_event_transcript_master.tsv",
        "contract_id": "event_transcript_master",
    },
    {
        "directory": "02_sequence_context",
        "stage_id": "TAA_S2_sequence_context",
        "artifact_id": "sequence_context_master",
        "filename": "01_sequence_context_master.tsv",
        "contract_id": "sequence_context_master",
    },
    {
        "directory": "03_peptide",
        "stage_id": "TAA_S3_peptide",
        "artifact_id": "peptide_occurrence",
        "filename": "02_peptide_occurrence.tsv",
        "contract_id": "peptide_occurrence",
    },
)

EXPECTED_COLUMNS = {
    "membership": (
        "source_id",
        "event_id",
        "transcript_id",
        "transcript_symbol",
        "gene_id",
        "gene_symbol",
        "frequency_gate_status",
        "frequency_gate_reason",
        "n_positive",
        "n_evaluable",
        "frequency",
        "median_tumor_tpm_positive",
        "gtex_transcript_id",
        "gtex_join_status",
        "gtex_safety_class",
        "gtex_safety_membership",
        "evidence_boundary",
    ),
    "event_transcript_master": (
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
    ),
    "sequence_context_master": (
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
    ),
    "peptide_occurrence": (
        "source_id",
        "event_id",
        "transcript_id",
        "context_type",
        "projection_model",
        "reading_frame",
        "orf_start_aa_1based",
        "orf_end_aa_1based",
        "peptide_sequence",
        "peptide_length",
        "peptide_start_aa_1based",
        "peptide_end_aa_1based",
        "peptide_coding_nt",
        "gene_id",
        "gene_symbol",
        "transcript_symbol",
        "evidence_boundary",
    ),
}

LEGAL_AA = set("ACDEFGHIKLMNPQRSTVWY")
PEPTIDE_LENGTHS = (8, 9, 10, 11)


def _count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _line in handle)


def _resolve_artifact_path(project_root: Path, mainline_root: Path, declared_path: str) -> Path:
    declared = Path(declared_path.strip())
    candidates: list[Path] = []
    formal_prefix = Path("02_publication_mainline") / "05_TAA"
    if declared.is_absolute():
        candidates.append(declared.resolve())
    else:
        try:
            relative = declared.relative_to(formal_prefix)
        except ValueError:
            relative = None
        if relative is not None:
            candidates.append((Path(mainline_root).resolve() / relative).resolve())
        candidates.append((Path(project_root).resolve() / declared).resolve())
    for candidate in candidates:
        if candidate.exists():
            return candidate
    return candidates[0]


def _require_stage_artifact(
    project_root: Path,
    mainline_root: Path,
    stage_root: Path,
    specification: dict[str, str],
) -> tuple[Path, dict[str, object]]:
    stage = Path(stage_root).resolve()
    if (stage / ".running").exists() or (stage / ".failed").exists():
        raise RuntimeError(f"Upstream TAA stage is incomplete or failed: {stage}")
    done_path = stage / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing upstream TAA completion seal: {done_path}")
    seal = json.loads(done_path.read_text(encoding="utf-8"))
    run_id = str(seal.get("run_id", "")).strip()
    if (
        not run_id
        or seal.get("stage_id") != specification["stage_id"]
        or seal.get("status") != "complete"
        or seal.get("blocking_qc_status") != "pass"
    ):
        raise ValueError(f"Invalid upstream completion seal: {done_path}")

    manifest_path = stage / "logs" / "05_output_manifest.tsv"
    if not manifest_path.is_file() or manifest_path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing upstream output manifest: {manifest_path}")
    with manifest_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = sorted(MANIFEST_REQUIRED_COLUMNS - set(reader.fieldnames or ()))
        if missing:
            raise ValueError(f"Upstream output manifest missing columns {missing}: {manifest_path}")
        manifest_rows = list(reader)
    if not manifest_rows:
        raise ValueError(f"Upstream output manifest has no rows: {manifest_path}")

    seen: set[tuple[str, str, str, str]] = set()
    required_rows: list[dict[str, str]] = []
    for row_number, row in enumerate(manifest_rows, start=2):
        key = tuple(
            row[field].strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen:
            raise ValueError(f"Blank or duplicate upstream manifest key at row {row_number}: {key}")
        if key[0] != run_id or key[1] != "TAA" or key[2] != specification["stage_id"]:
            raise ValueError("Upstream output manifest identity differs from its completion seal")
        seen.add(key)
        if key[3] == specification["artifact_id"]:
            required_rows.append(row)
    if len(required_rows) != 1:
        raise ValueError(
            "Upstream manifest must identify exactly one consumed artifact: "
            f"{specification['artifact_id']}"
        )

    row = required_rows[0]
    artifact = _resolve_artifact_path(Path(project_root), Path(mainline_root), row["artifact_path"])
    expected = (stage / specification["filename"]).resolve()
    if artifact != expected:
        raise ValueError(
            "Upstream manifest does not identify the canonical consumed artifact: "
            f"observed={artifact};expected={expected}"
        )
    if not artifact.is_file():
        raise FileNotFoundError(f"Missing upstream consumed artifact: {artifact}")
    observed_size = artifact.stat().st_size
    observed_rows = _count_tsv_rows(artifact)
    if str(observed_size) != row["file_size_bytes"].strip():
        raise ValueError(f"Upstream artifact size differs from manifest: {artifact}")
    if str(observed_rows) != row["row_count"].strip():
        raise ValueError(f"Upstream artifact row count differs from manifest: {artifact}")
    return artifact, seal


def admit_stage_chain(
    project_root: Path, mainline_root: Path
) -> tuple[dict[str, Path], dict[str, dict[str, object]]]:
    """Admit the four consumed tables without calculating or validating hashes."""
    outputs = Path(mainline_root) / "02_output"
    paths: dict[str, Path] = {}
    seals: dict[str, dict[str, object]] = {}
    completed: list[datetime] = []
    for specification in STAGE_INPUTS:
        stage_root = outputs / specification["directory"]
        path, seal = _require_stage_artifact(
            Path(project_root), Path(mainline_root), stage_root, specification
        )
        paths[specification["artifact_id"]] = path
        seals[specification["stage_id"]] = seal
        completed.append(datetime.fromisoformat(str(seal["completed_at_utc"])))
    if completed != sorted(completed):
        raise ValueError("TAA S0-S3 completion times do not form one ordered generation")
    return paths, seals


def validate_exact_columns(
    table_id: str, rows: list[dict[str, str]], expected_columns: tuple[str, ...]
) -> None:
    if not rows:
        raise ValueError(f"TAA S4 received empty input table: {table_id}")
    observed = tuple(rows[0])
    if observed != expected_columns:
        raise ValueError(
            f"TAA S4 input schema mismatch for {table_id}: "
            f"observed={observed};expected={expected_columns}"
        )
    if any(tuple(row) != observed for row in rows):
        raise ValueError(f"TAA S4 input rows have inconsistent schema: {table_id}")


def validate_biological_lineage(
    membership_rows: list[dict[str, str]],
    event_transcript_rows: list[dict[str, str]],
    context_rows: list[dict[str, str]],
    occurrences: list[dict[str, str]],
) -> dict[str, int]:
    """Validate frequency, transcript, context, and peptide lineage end to end."""
    membership: dict[str, dict[str, str]] = {}
    for row_number, row in enumerate(membership_rows, start=2):
        if row["source_id"] != "TAA":
            raise ValueError(f"Non-TAA S0 membership row at line {row_number}")
        event_id = row["event_id"]
        if event_id in membership:
            raise ValueError(f"Duplicate S0 event membership: {event_id}")
        membership[event_id] = row
        if row["frequency_gate_status"] not in {"included", "excluded"}:
            raise ValueError(f"Invalid S0 frequency gate status: {event_id}")
        n_positive = int(row["n_positive"])
        n_evaluable = int(row["n_evaluable"])
        frequency = float(row["frequency"])
        if (
            n_evaluable <= 0
            or n_positive < 0
            or n_positive > n_evaluable
            or not math.isclose(
                frequency,
                n_positive / n_evaluable,
                rel_tol=1e-12,
                abs_tol=1e-12,
            )
        ):
            raise ValueError(f"Invalid S0 frequency numerator/denominator: {event_id}")

    relations: dict[tuple[str, str], dict[str, str]] = {}
    source_by_event: dict[str, dict[str, str]] = {}
    transcript_genes: dict[str, set[str]] = defaultdict(set)
    for row in event_transcript_rows:
        if row["source_id"] != "TAA":
            raise ValueError("S1 event-transcript master contains a non-TAA row")
        event_id = row["event_id"]
        s0_row = membership.get(event_id)
        if s0_row is None or s0_row["frequency_gate_status"] != "included":
            raise ValueError(f"S1 relation does not trace to included S0 event: {event_id}")
        key = (event_id, row["transcript_id"])
        if key in relations:
            raise ValueError(f"Duplicate S1 event-transcript relation: {key}")
        relations[key] = row
        if row["transcript_selection"] not in {
            "source_transcript",
            "same_gene_isoform_comparator",
        }:
            raise ValueError(f"Invalid S1 transcript role: {key}")
        transcript_genes[row["transcript_id"]].add(row["gene_id"])
        if row["transcript_selection"] == "source_transcript":
            if event_id in source_by_event:
                raise ValueError(f"Multiple S1 source transcripts for event: {event_id}")
            source_by_event[event_id] = row
    if any(len(genes) != 1 for genes in transcript_genes.values()):
        raise ValueError("One versioned TAA transcript is assigned to conflicting genes")
    included_events = {
        event_id
        for event_id, row in membership.items()
        if row["frequency_gate_status"] == "included"
    }
    if set(source_by_event) != included_events:
        raise ValueError("S1 source-transcript set does not equal included S0 events")
    for event_id, source in source_by_event.items():
        s0_row = membership[event_id]
        identity_fields = (
            "transcript_id",
            "transcript_symbol",
            "gene_id",
            "gene_symbol",
        )
        if any(source[field] != s0_row[field] for field in identity_fields):
            raise ValueError(f"S0-S1 source identity mismatch: {event_id}")

    contexts: dict[tuple[str, ...], dict[str, str]] = {}
    source_contexts: dict[tuple[str, str], dict[str, str]] = {}
    for row in context_rows:
        if row["source_id"] != "TAA":
            raise ValueError("S2 sequence-context master contains a non-TAA row")
        relation = relations.get((row["event_id"], row["transcript_id"]))
        if relation is None:
            raise ValueError("S2 context is absent from the S1 relation universe")
        identity_fields = (
            "transcript_symbol",
            "gene_id",
            "gene_symbol",
            "protein_id",
            "transcript_selection",
            "reference_annotation_version",
        )
        if any(row[field] != relation[field] for field in identity_fields):
            raise ValueError(
                f"S1-S2 context identity mismatch: {row['event_id']}|{row['transcript_id']}"
            )
        protein = row["isoform_protein_sequence"]
        cds = row["isoform_cds_nt"]
        if (
            row["context_type"] != "taa_transcript_isoform"
            or row["projection_model"] != "exact_versioned_gencode_transcript"
            or row["reading_frame"] != "0"
            or row["orf_start_aa_1based"] != "1"
            or int(row["orf_end_aa_1based"]) != len(protein)
            or row["cds_completeness_status"] != "complete"
            or row["partial_cds_flags"]
            or int(row["cds_length_nt"]) != len(cds)
            or len(cds) != 3 * len(protein)
            or row["sequence_reconstruction_status"] != "exact_gencode_cds_protein_round_trip"
            or row["transcript_round_trip_status"] != "exact_cds_within_same_version_transcript"
            or row["cds_round_trip_status"] != "exact_genome_assembled_cds_matches_registered_cds"
        ):
            raise ValueError(
                "S2 context is not an exact complete native-isoform translation: "
                f"{row['event_id']}|{row['transcript_id']}"
            )
        key = (
            row["event_id"],
            row["transcript_id"],
            row["context_type"],
            row["projection_model"],
            row["reading_frame"],
            row["orf_start_aa_1based"],
            row["orf_end_aa_1based"],
        )
        if key in contexts:
            raise ValueError(f"Duplicate S2 context lineage key: {key}")
        contexts[key] = row
        if row["transcript_selection"] == "source_transcript":
            relation_key = (row["event_id"], row["transcript_id"])
            if relation_key in source_contexts:
                raise ValueError(f"Multiple S2 source contexts: {relation_key}")
            source_contexts[relation_key] = row

    observed_by_context: Counter[tuple[str, ...]] = Counter()
    for row in occurrences:
        if row["source_id"] != "TAA":
            raise ValueError("S3 peptide occurrence contains a non-TAA row")
        event_id = row["event_id"]
        s0_row = membership.get(event_id)
        if s0_row is None or s0_row["frequency_gate_status"] != "included":
            raise ValueError(f"S3 peptide traces to non-included S0 event: {event_id}")
        context_key = (
            event_id,
            row["transcript_id"],
            row["context_type"],
            row["projection_model"],
            row["reading_frame"],
            row["orf_start_aa_1based"],
            row["orf_end_aa_1based"],
        )
        context = contexts.get(context_key)
        if context is None or context["transcript_selection"] != "source_transcript":
            raise ValueError("S3 occurrence is orphaned from an S2 source context")
        for field in ("transcript_id", "transcript_symbol", "gene_id", "gene_symbol"):
            if row[field] != s0_row[field]:
                raise ValueError(f"S0-S3 source identity mismatch: {event_id}|{field}")
        peptide = row["peptide_sequence"]
        peptide_length = int(row["peptide_length"])
        start = int(row["peptide_start_aa_1based"])
        end = int(row["peptide_end_aa_1based"])
        if (
            peptide_length not in PEPTIDE_LENGTHS
            or len(peptide) != peptide_length
            or set(peptide) - LEGAL_AA
            or start < 1
            or end != start + peptide_length - 1
        ):
            raise ValueError(f"Invalid S3 peptide entity: {event_id}|{peptide}")
        protein = context["isoform_protein_sequence"]
        cds = context["isoform_cds_nt"]
        if protein[start - 1 : end] != peptide:
            raise ValueError(f"S3 peptide does not match its S2 protein: {event_id}")
        nt_start = (start - 1) * 3
        if cds[nt_start : nt_start + peptide_length * 3] != row["peptide_coding_nt"]:
            raise ValueError(f"S3 coding NT does not match its S2 CDS: {event_id}")
        observed_by_context[context_key] += 1

    expected_occurrences = 0
    for context in source_contexts.values():
        protein_length = len(context["isoform_protein_sequence"])
        expected = sum(max(0, protein_length - length + 1) for length in PEPTIDE_LENGTHS)
        key = (
            context["event_id"],
            context["transcript_id"],
            context["context_type"],
            context["projection_model"],
            context["reading_frame"],
            context["orf_start_aa_1based"],
            context["orf_end_aa_1based"],
        )
        if observed_by_context[key] != expected:
            raise ValueError(
                "S3 occurrence coverage is incomplete for source context: "
                f"{key};observed={observed_by_context[key]};expected={expected}"
            )
        expected_occurrences += expected
    if len(occurrences) != expected_occurrences:
        raise ValueError("S3 occurrence count does not close against S2 source proteins")
    return {
        "n_expected_occurrences": expected_occurrences,
        "n_source_contexts": len(source_contexts),
        "n_source_events": len({key[0] for key in source_contexts}),
    }
