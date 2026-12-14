# Biological logic | SNVs and indels | S3 Peptide generation
# Admit primary S2 contexts with consistent coding sequence, protein sequence and
# altered-region coordinates.
# A pure in-frame deletion can have zero new residues.
# Its changed region is a junction and must remain available for a spanning window.

"""Read and biologically validate SNV/INDEL S3 sequence contexts."""

from __future__ import annotations

import csv
import json
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
SOURCE_IDS = ("SNV", "INDEL")
UPSTREAM_STAGE_ID = "S2"
PRIMARY_CONTEXT_STATUS = "primary_protein_event_context"
ALLOWED_CONTEXT_STATUSES = frozenset(
    {
        PRIMARY_CONTEXT_STATUS,
        "secondary_equivalent_protein_event_context",
        "conflicting_protein_event_context",
    }
)
ALLOWED_EFFECT_ROUTES = {
    "SNV": frozenset({"missense"}),
    "INDEL": frozenset({"frameshift", "inframe_indel"}),
}
ALLOWED_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_NUCLEOTIDES = frozenset("ACGT")
# =============================================================================


CONTEXT_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "variant_id",
    "genome_build",
    "transcript_symbol",
    "transcript_id",
    "context_id",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "effect_route",
    "source_hgvsc",
    "hgvsc",
    "hgvsp",
    "transcript_strand",
    "reference_bundle_id",
    "reference_annotation_version",
    "reference_genome_build",
    "reference_gtf",
    "reference_genome_fasta",
    "coordinate_system",
    "wt_coding_sequence",
    "mut_coding_sequence",
    "wt_cds_translation",
    "wt_protein_sequence",
    "mut_protein_sequence",
    "changed_region_start_aa_1based",
    "changed_region_end_aa_1based",
    "wt_reference_context_nt",
    "mut_sequence_context_nt",
    "wt_reference_protein_context_aa",
    "mut_protein_context_aa",
    "hgvsc_transcript_match_status",
    "hgvsc_ref_match_status",
    "translation_table",
    "reference_protein_id",
    "reference_protein_fasta",
    "wt_reference_translation_status",
    "reference_translation_exact_match",
    "reference_translation_compatible",
    "reference_translation_rule",
    "sequence_reconstruction_status",
    "context_selection_status",
)


def require_file(path: Path, label: str) -> Path:
    """Require one non-empty ordinary file."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")
    return path


def require_upstream_complete(stage_root: Path) -> dict[str, object]:
    """Require a completed S2 run without checking manifests, hashes or seals."""
    stage_root = Path(stage_root)
    conflicts = [
        marker.name
        for marker in (stage_root / ".running", stage_root / ".failed")
        if marker.exists()
    ]
    if conflicts:
        raise RuntimeError(f"Upstream S2 has incomplete/failure markers: {stage_root};{conflicts}")
    done_path = require_file(stage_root / ".done", "S2 completion marker")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        payload.get("stage_id") != UPSTREAM_STAGE_ID
        or payload.get("status") != "complete"
        or payload.get("blocking_qc_status") != "pass"
        or not str(payload.get("run_id", "")).strip()
    ):
        raise ValueError(f"Invalid S2 completion marker: {done_path}")
    return payload


def read_tsv(
    path: Path,
    expected_columns: tuple[str, ...] | None = None,
) -> list[dict[str, str]]:
    """Read one strict UTF-8 TSV with a fixed-width header."""
    path = require_file(path, "TSV")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = tuple(reader.fieldnames or ())
        if not fields or any(not field for field in fields):
            raise ValueError(f"TSV lacks a valid header: {path}")
        if len(fields) != len(set(fields)):
            raise ValueError(f"TSV has duplicate header fields: {path}")
        if expected_columns is not None and fields != expected_columns:
            raise ValueError(
                f"SNV/INDEL S3 input schema drift: {path};"
                f"observed={fields};expected={expected_columns}"
            )
        rows: list[dict[str, str]] = []
        for row_number, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"TSV row width differs from header: {path}:{row_number}")
            rows.append(row)
    return rows


def _integer(row: dict[str, str], field: str, row_number: int) -> int:
    try:
        return int(row[field])
    except ValueError as error:
        raise ValueError(
            f"Invalid integer in S2 context row {row_number}: {field}={row[field]!r}"
        ) from error


def validate_contexts(
    rows: list[dict[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Validate S2 lineage and return all rows plus peptide-eligible primaries."""
    if not rows:
        raise ValueError("SNV/INDEL S3 has no S2 sequence contexts")
    context_keys: set[tuple[str, ...]] = set()
    primary_contexts: list[dict[str, str]] = []
    for row_number, row in enumerate(rows, start=2):
        context_key = (
            row["source_id"],
            row["event_id"],
            row["variant_id"],
            row["transcript_id"],
            row["context_id"],
        )
        if any(not value.strip() for value in context_key):
            raise ValueError(f"Blank S2 biological context key at row {row_number}: {context_key}")
        if context_key in context_keys:
            raise ValueError(
                f"Duplicate S2 biological context key at row {row_number}: {context_key}"
            )
        context_keys.add(context_key)

        source_id = row["source_id"]
        status = row["context_selection_status"]
        if source_id not in SOURCE_IDS:
            raise ValueError(f"Unexpected S2 source_id at row {row_number}: {source_id}")
        if status not in ALLOWED_CONTEXT_STATUSES:
            raise ValueError(
                f"Unexpected S2 context selection status at row {row_number}: {status}"
            )
        if status != PRIMARY_CONTEXT_STATUS:
            continue

        required_lineage = (
            "source_gene_symbol",
            "source_event_id",
            "gene_id",
            "gene_symbol",
            "gene_identity_source",
            "gene_identity_status",
            "protein_change",
            "genome_build",
            "transcript_symbol",
            "context_type",
            "projection_model",
            "effect_route",
            "hgvsc",
            "hgvsp",
            "transcript_strand",
            "reference_bundle_id",
            "reference_annotation_version",
            "reference_genome_build",
            "coordinate_system",
            "reference_protein_id",
            "reference_protein_fasta",
        )
        blank_lineage = [field for field in required_lineage if not row[field].strip()]
        if blank_lineage:
            raise ValueError(f"Blank primary S2 lineage at row {row_number}: {blank_lineage}")
        if row["effect_route"] not in ALLOWED_EFFECT_ROUTES[source_id]:
            raise ValueError(
                f"Source/effect-route mismatch at S2 row {row_number}: "
                f"{source_id}/{row['effect_route']}"
            )
        if row["sequence_reconstruction_status"] != "sequence_reconstructed_peptide_eligible":
            raise ValueError(f"Primary S2 context is not peptide eligible at row {row_number}")
        if row["context_type"] != "mutant_protein_context":
            raise ValueError(f"Unexpected S2 context type at row {row_number}")
        if not row["transcript_id"].startswith("ENST"):
            raise ValueError(f"Non-GENCODE transcript at S2 row {row_number}")
        if row["transcript_strand"] not in {"+", "-"}:
            raise ValueError(f"Invalid transcript strand at S2 row {row_number}")

        wt_protein = row["wt_protein_sequence"]
        mut_protein = row["mut_protein_sequence"]
        wt_coding = row["wt_coding_sequence"]
        mut_coding = row["mut_coding_sequence"]
        if (
            not wt_protein
            or not mut_protein
            or set(wt_protein) - ALLOWED_AMINO_ACIDS
            or set(mut_protein) - ALLOWED_AMINO_ACIDS
        ):
            raise ValueError(f"Invalid S2 protein alphabet at row {row_number}")
        if (
            not wt_coding
            or not mut_coding
            or set(wt_coding) - ALLOWED_NUCLEOTIDES
            or set(mut_coding) - ALLOWED_NUCLEOTIDES
        ):
            raise ValueError(f"Invalid S2 coding sequence alphabet at row {row_number}")
        if len(wt_coding) < 3 * len(wt_protein) or len(mut_coding) < 3 * len(mut_protein):
            raise ValueError(f"S2 coding sequence is shorter than its protein at row {row_number}")

        orf_start = _integer(row, "orf_start_aa_1based", row_number)
        orf_end = _integer(row, "orf_end_aa_1based", row_number)
        changed_start = _integer(row, "changed_region_start_aa_1based", row_number)
        changed_end = _integer(row, "changed_region_end_aa_1based", row_number)
        # A pure in-frame deletion changes a junction, with zero new residues.
        deletion_size = len(wt_protein) - len(mut_protein)
        deletion_junction = (
            row["effect_route"] == "inframe_indel"
            and changed_end == changed_start - 1
            and 0 <= changed_end <= len(mut_protein)
            and deletion_size > 0
            and mut_protein == wt_protein[:changed_end] + wt_protein[changed_end + deletion_size :]
        )
        if row["reading_frame"] not in {"0", "1", "2"}:
            raise ValueError(f"Invalid S2 reading frame at row {row_number}")
        if not (
            orf_start == 1
            and orf_end == len(mut_protein)
            and (orf_start <= changed_start <= changed_end <= orf_end or deletion_junction)
        ):
            raise ValueError(f"Invalid S2 ORF/altered-region coordinates at row {row_number}")
        prefix_end = changed_start - 1
        if wt_protein[:prefix_end] != mut_protein[:prefix_end]:
            raise ValueError(f"S2 WT/MUT prefix diverges before altered region at row {row_number}")
        if not deletion_junction and (
            wt_protein[changed_start - 1 : changed_end]
            == mut_protein[changed_start - 1 : changed_end]
        ):
            raise ValueError(f"S2 altered region contains no amino-acid change at row {row_number}")
        if row["translation_table"] not in {"1", "2"}:
            raise ValueError(f"Unsupported translation table at S2 row {row_number}")
        primary_contexts.append(row)

    if not primary_contexts:
        raise ValueError("SNV/INDEL S3 has no primary peptide-eligible sequence contexts")
    return rows, primary_contexts


def load_inputs(
    s2_root: Path,
    context_path: Path,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """Load the completed S2 context table used by S3."""
    require_upstream_complete(s2_root)
    return validate_contexts(read_tsv(context_path, CONTEXT_COLUMNS))
