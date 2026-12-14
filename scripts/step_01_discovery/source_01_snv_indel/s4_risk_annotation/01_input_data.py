# Biological logic | SNVs and indels | S4 Reference and risk assessment
# Verify the incoming peptide against its occurrence coordinates, coding nucleotides
# and translated sequence.
# Retain the event, variant and transcript associated with each window.
# Missing or inconsistent sequence evidence must stop admission before the reference screen.

"""Read and biologically validate SNV/INDEL S4 inputs."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from Bio.Seq import Seq

# =============================================================================
# Parameters
# =============================================================================
SOURCE_IDS = ("SNV", "INDEL")
UPSTREAM_STAGE_ID = "S3"
HLA_PEPTIDE_LENGTHS = {
    "HLA-I": frozenset(range(8, 12)),
    "HLA-II": frozenset(range(13, 26)),
}
ALLOWED_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_NUCLEOTIDES = frozenset("ACGT")
NOT_APPLICABLE = "not_applicable"
FRAMESHIFT_NOVEL_TAIL_WT_POLICY = "not_applicable_frameshift_novel_tail"
FRAMESHIFT_TERMINAL_WT_POLICY = "not_applicable_frameshift_tail_beyond_wt_terminus"
FRAMESHIFT_NOT_APPLICABLE_POLICIES = frozenset(
    {FRAMESHIFT_NOVEL_TAIL_WT_POLICY, FRAMESHIFT_TERMINAL_WT_POLICY}
)
# =============================================================================


OCCURRENCE_COLUMNS = (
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
    "transcript_symbol",
    "transcript_id",
    "context_id",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "peptide_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "changed_region_start_aa_1based",
    "changed_region_end_aa_1based",
    "changed_region_overlap_aa_count",
    "mutant_peptide_coding_nt",
    "wt_control_peptide",
    "wt_control_coding_nt",
    "wt_control_policy",
    "wt_mut_aa_hamming_distance",
    "wt_mut_nt_hamming_distance",
    "absent_from_full_length_wt_protein",
    "wt_full_length_occurrence_count",
    "translation_table",
)


def require_file(path: Path, label: str) -> Path:
    """Require one non-empty input file."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")
    return path


def require_upstream_complete(stage_root: Path) -> dict[str, object]:
    """Require a completed S3 run without checking a hash or seal."""
    stage_root = Path(stage_root)
    conflicts = [
        marker.name
        for marker in (stage_root / ".running", stage_root / ".failed")
        if marker.exists()
    ]
    if conflicts:
        raise RuntimeError(f"Upstream S3 has incomplete/failure markers: {stage_root};{conflicts}")
    done_path = require_file(stage_root / ".done", "S3 completion marker")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        payload.get("stage_id") != UPSTREAM_STAGE_ID
        or payload.get("status") != "complete"
        or payload.get("blocking_qc_status") != "pass"
        or not str(payload.get("run_id", "")).strip()
    ):
        raise ValueError(f"Invalid S3 completion marker: {done_path}")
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
                f"SNV/INDEL S4 input schema drift: {path};"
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
        raise ValueError(f"Invalid integer at S3 row {row_number}: {field}") from error


def _translate(sequence: str, row_number: int, label: str) -> str:
    if len(sequence) % 3:
        raise ValueError(f"Non-codon-complete {label} at S3 row {row_number}")
    return str(Seq(sequence).translate(table=1, to_stop=False))


def validate_occurrences(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Validate occurrence grain, HLA lengths, altered overlap and AA/NT pairs."""
    if not rows:
        raise ValueError("SNV/INDEL S4 has no S3 peptide occurrences")
    occurrence_keys: set[tuple[str, ...]] = set()
    for row_number, row in enumerate(rows, start=2):
        required_lineage = (
            "source_gene_symbol",
            "source_event_id",
            "gene_id",
            "gene_symbol",
            "gene_identity_source",
            "gene_identity_status",
            "event_id",
            "protein_change",
            "variant_id",
            "transcript_symbol",
            "transcript_id",
            "context_id",
            "context_type",
            "projection_model",
            "peptide_id",
            "wt_control_policy",
        )
        blank_lineage = [field for field in required_lineage if not row[field].strip()]
        if blank_lineage:
            raise ValueError(f"Blank S3 biological lineage at row {row_number}: {blank_lineage}")
        occurrence_key = tuple(
            row[field]
            for field in (
                "source_id",
                "event_id",
                "variant_id",
                "transcript_id",
                "context_id",
                "peptide_sequence",
                "peptide_start_aa_1based",
                "peptide_end_aa_1based",
            )
        )
        if any(not value.strip() for value in occurrence_key):
            raise ValueError(f"Blank S3 occurrence key at row {row_number}: {occurrence_key}")
        if occurrence_key in occurrence_keys:
            raise ValueError(f"Duplicate S3 occurrence key at row {row_number}: {occurrence_key}")
        occurrence_keys.add(occurrence_key)

        source_id = row["source_id"]
        peptide = row["peptide_sequence"].strip().upper()
        wt_peptide = row["wt_control_peptide"].strip()
        mutant_nt = row["mutant_peptide_coding_nt"].strip().upper()
        wt_nt = row["wt_control_coding_nt"].strip()
        wt_policy = row["wt_control_policy"].strip()
        controlled_not_applicable = (
            wt_peptide == NOT_APPLICABLE
            and wt_nt == NOT_APPLICABLE
            and wt_policy in FRAMESHIFT_NOT_APPLICABLE_POLICIES
        )
        mhc_class = row["mhc_class"]
        peptide_length = _integer(row, "peptide_length", row_number)
        peptide_start = _integer(row, "peptide_start_aa_1based", row_number)
        peptide_end = _integer(row, "peptide_end_aa_1based", row_number)
        orf_start = _integer(row, "orf_start_aa_1based", row_number)
        orf_end = _integer(row, "orf_end_aa_1based", row_number)
        changed_start = _integer(row, "changed_region_start_aa_1based", row_number)
        changed_end = _integer(row, "changed_region_end_aa_1based", row_number)
        overlap = _integer(row, "changed_region_overlap_aa_count", row_number)

        if source_id not in SOURCE_IDS:
            raise ValueError(f"Unexpected source_id at S3 row {row_number}: {source_id}")
        if (
            row["peptide_sequence"] != peptide
            or row["mutant_peptide_coding_nt"] != mutant_nt
            or row["wt_control_peptide"] != wt_peptide
            or row["wt_control_coding_nt"] != wt_nt
        ):
            raise ValueError(f"Non-canonical sequence case/whitespace at S3 row {row_number}")
        if mhc_class not in HLA_PEPTIDE_LENGTHS:
            raise ValueError(f"Unexpected MHC class at S3 row {row_number}: {mhc_class}")
        if peptide_length not in HLA_PEPTIDE_LENGTHS[mhc_class] or len(peptide) != peptide_length:
            raise ValueError(f"Peptide length/class drift at S3 row {row_number}")
        if row["peptide_id"] != f"{source_id} {peptide}":
            raise ValueError(f"Peptide ID drift at S3 row {row_number}")
        if set(peptide) - ALLOWED_AMINO_ACIDS:
            raise ValueError(f"Invalid amino acid at S3 row {row_number}")
        if set(mutant_nt) - ALLOWED_NUCLEOTIDES:
            raise ValueError(f"Invalid nucleotide at S3 row {row_number}")
        if len(mutant_nt) != 3 * peptide_length:
            raise ValueError(f"WT/MUT peptide length mismatch at S3 row {row_number}")
        if _translate(mutant_nt, row_number, "mutant peptide NT") != peptide:
            raise ValueError(f"Mutant peptide AA/NT translation mismatch at S3 row {row_number}")
        if wt_policy in FRAMESHIFT_NOT_APPLICABLE_POLICIES and not controlled_not_applicable:
            raise ValueError(
                f"Controlled frameshift WT policy lacks the exact NA pair at S3 row {row_number}"
            )
        if controlled_not_applicable:
            if source_id != "INDEL" or "fs" not in row["protein_change"].lower():
                raise ValueError(
                    f"Controlled frameshift WT NA is not a frameshift INDEL at S3 row {row_number}"
                )
            if (
                row["wt_mut_aa_hamming_distance"].strip()
                or row["wt_mut_nt_hamming_distance"].strip()
            ):
                raise ValueError(
                    f"Controlled frameshift WT NA has a Hamming distance at S3 row {row_number}"
                )
            if wt_policy == FRAMESHIFT_NOVEL_TAIL_WT_POLICY and peptide_start < changed_start:
                raise ValueError(
                    "Frameshift novel-tail WT NA is not fully downstream of the "
                    f"changed-frame boundary at S3 row {row_number}"
                )
            if wt_policy == FRAMESHIFT_TERMINAL_WT_POLICY and peptide_start >= changed_start:
                raise ValueError(
                    "Frameshift terminal WT NA should use the novel-tail policy "
                    f"when the whole peptide is downstream at S3 row {row_number}"
                )
        else:
            if (
                not wt_peptide
                or not wt_nt
                or wt_peptide == NOT_APPLICABLE
                or wt_nt == NOT_APPLICABLE
                or set(wt_peptide) - ALLOWED_AMINO_ACIDS
                or set(wt_nt) - ALLOWED_NUCLEOTIDES
                or len(wt_peptide) != peptide_length
                or len(wt_nt) != 3 * peptide_length
            ):
                raise ValueError(f"Invalid or incomplete WT peptide pair at S3 row {row_number}")
            if _translate(wt_nt, row_number, "WT peptide NT") != wt_peptide:
                raise ValueError(f"WT peptide AA/NT translation mismatch at S3 row {row_number}")
        if peptide_end - peptide_start + 1 != peptide_length:
            raise ValueError(f"Peptide coordinate length mismatch at S3 row {row_number}")
        if not (
            1 <= orf_start <= peptide_start <= peptide_end <= orf_end
            and orf_start <= changed_start <= changed_end <= orf_end
        ):
            raise ValueError(f"Peptide/altered coordinates escape ORF at S3 row {row_number}")
        expected_overlap = max(
            0,
            min(peptide_end, changed_end) - max(peptide_start, changed_start) + 1,
        )
        if overlap != expected_overlap or overlap < 1:
            raise ValueError(
                f"Peptide does not correctly cover altered region at S3 row {row_number}"
            )
        if (
            row["absent_from_full_length_wt_protein"] != "True"
            or _integer(row, "wt_full_length_occurrence_count", row_number) != 0
        ):
            raise ValueError(
                f"S3 peptide is not absent from its full-length WT protein at row {row_number}"
            )
        if row["translation_table"] != "1" or row["reading_frame"] != "0":
            raise ValueError(f"Translation/frame drift at S3 row {row_number}")
        valid_wt_policy = (
            wt_policy.startswith("same_transcript_coordinate_equal_length_")
            or wt_policy in FRAMESHIFT_NOT_APPLICABLE_POLICIES
        )
        if row["context_type"] != "mutant_protein_context" or not valid_wt_policy:
            raise ValueError(f"Sequence-context/WT-control policy drift at S3 row {row_number}")
        if not controlled_not_applicable:
            aa_distance = sum(left != right for left, right in zip(peptide, wt_peptide))
            nt_distance = sum(left != right for left, right in zip(mutant_nt, wt_nt))
            if _integer(row, "wt_mut_aa_hamming_distance", row_number) != aa_distance:
                raise ValueError(f"WT/MUT AA distance drift at S3 row {row_number}")
            if _integer(row, "wt_mut_nt_hamming_distance", row_number) != nt_distance:
                raise ValueError(f"WT/MUT NT distance drift at S3 row {row_number}")
            if aa_distance < 1 or nt_distance < 1:
                raise ValueError(f"WT and MUT peptide are identical at S3 row {row_number}")
    return rows


def load_inputs(
    s3_root: Path,
    occurrence_path: Path,
    proteome_paths: tuple[Path, ...],
) -> tuple[list[dict[str, str]], tuple[Path, ...]]:
    """Load the formal S3 relation and the two configured human proteomes."""
    require_upstream_complete(s3_root)
    resolved_proteomes = tuple(
        require_file(path, f"human proteome FASTA {index}").resolve()
        for index, path in enumerate(proteome_paths, start=1)
    )
    occurrences = validate_occurrences(read_tsv(occurrence_path, OCCURRENCE_COLUMNS))
    return occurrences, resolved_proteomes
