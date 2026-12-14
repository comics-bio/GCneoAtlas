# Biological logic | RNA editing | S3 Peptide generation
# Admit S2 contexts with explicit WT and edited sequence, a single coding substitution and a
# mapped amino acid change.
# Keep HLA-I lengths 8–11 aa separate from the 13–25 aa HLA-II interface.
# Refuse inconsistent sequence or position fields.

"""Read and validate Editing S3 sequence-context inputs and length contracts.

One input row is one RNA-editing event on one exact versioned transcript and
its independently reconstructed WT/MUT coding context. S3 reads the stable S2
table directly and does not use an upstream checksum or completion seal.
"""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S3"
GENOME_BUILD = "GRCh38"
ANNOTATION_VERSION = "GENCODE_v49"
HLA_I_LENGTHS = (8, 9, 10, 11)
HLA_II_INTERFACE_LENGTHS = tuple(range(13, 26))
ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_NT = frozenset("ACGT")

PROJECT_ROOT_ENV = "EDITING_PROJECT_ROOT"
S2_ROOT_ENV = "EDITING_S2_OUTPUT_ROOT"
S3_ROOT_ENV = "EDITING_S3_OUTPUT_ROOT"
# =============================================================================

STAGE_ROOT = Path(__file__).resolve().parent

CONTEXT_COLUMNS = (
    "source_id",
    "editing_site_id",
    "event_id",
    "context_id",
    "gene_id",
    "gene_symbol",
    "transcript_id",
    "protein_id",
    "chromosome",
    "position_1based",
    "ref",
    "alt",
    "strand",
    "editing_class",
    "editing_direction_status",
    "transcript_consequence",
    "genome_build",
    "annotation_version",
    "coordinate_system",
    "hgvsc",
    "hgvsp",
    "protein_change",
    "cds_position_1based",
    "changed_aa_position_1based",
    "wt_aa",
    "mutant_aa",
    "transcript_selection",
    "expression_status",
    "n_expression_evaluable",
    "n_expression_tpm_resolved",
    "n_expression_positive",
    "expression_threshold_tpm",
    "recurrently_expressed_transcript",
    "cohort_id",
    "n_positive",
    "n_evaluable",
    "frequency",
    "frequency_level",
    "deduplication_unit",
    "denominator_definition",
    "context_type",
    "projection_model",
    "reading_frame",
    "cds_codon_position_0based",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "wt_coding_sequence",
    "altered_coding_sequence",
    "reference_sequence",
    "altered_sequence",
    "changed_region_start_aa_1based",
    "changed_region_end_aa_1based",
    "reference_protein_id",
    "reference_protein_fasta",
    "wt_reference_translation_status",
    "cds_segments_1based_closed",
    "cds_fetch_intervals_0based_half_open",
    "sequence_order_rule",
    "context_qc_status",
    "academic_id",
    "genomic_ref",
    "genomic_alt",
    "transcript_ref",
    "transcript_alt",
)


def project_root() -> Path:
    """Return the configured 02_project root without importing project code."""
    return Path(os.environ.get(PROJECT_ROOT_ENV, str(STAGE_ROOT.parents[3]))).resolve()


def mainline_root(root: Path) -> Path:
    return Path(root) / "02_publication_mainline" / "04_editing"


def input_paths(root: Path) -> dict[str, Path]:
    mainline = mainline_root(root)
    s2_root = Path(
        os.environ.get(
            S2_ROOT_ENV,
            str(mainline / "02_output" / "02_sequence_context"),
        )
    )
    return {
        "s2_context": s2_root / "01_sequence_context_master.tsv",
    }


def output_root(root: Path) -> Path:
    default = mainline_root(root) / "02_output" / "03_peptide"
    return Path(os.environ.get(S3_ROOT_ENV, str(default)))


def require_file(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")
    return path


def read_tsv(
    path: Path,
    expected_columns: tuple[str, ...] | None = None,
) -> list[dict[str, str]]:
    """Read one strict UTF-8 TSV with a unique fixed-width header."""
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
                f"TSV schema differs from the Editing S3 contract: {path};"
                f"observed={fields};expected={expected_columns}"
            )
        rows: list[dict[str, str]] = []
        for row_number, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"TSV row width differs from its header: {path}:{row_number}")
            rows.append(row)
    return rows


def _integer(row: dict[str, str], field: str, row_number: int) -> int:
    try:
        return int(row[field])
    except ValueError as error:
        raise ValueError(
            f"Invalid integer in Editing S2 context row {row_number}: {field}"
        ) from error


def _number(row: dict[str, str], field: str, row_number: int) -> float:
    try:
        value = float(row[field])
    except ValueError as error:
        raise ValueError(
            f"Invalid number in Editing S2 context row {row_number}: {field}"
        ) from error
    if not math.isfinite(value):
        raise ValueError(f"Non-finite number in Editing S2 context row {row_number}: {field}")
    return value


def validate_contexts(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Validate S2 identity, row grain, denominators and missense boundaries."""
    seen_keys: set[tuple[str, str, str, str]] = set()
    seen_context_ids: set[str] = set()
    for row_number, row in enumerate(rows, start=2):
        key = (
            row["source_id"],
            row["event_id"],
            row["transcript_id"],
            row["context_id"],
        )
        if any(not value.strip() for value in key):
            raise ValueError(f"Blank S2 context key at row {row_number}: {key}")
        if key in seen_keys:
            raise ValueError(f"Duplicate S2 context key at row {row_number}: {key}")
        if row["context_id"] in seen_context_ids:
            raise ValueError(
                f"Duplicate Editing context_id at row {row_number}: {row['context_id']}"
            )
        seen_keys.add(key)
        seen_context_ids.add(row["context_id"])

        expected_context_id = (
            f"Editing|{row['event_id']}|{row['transcript_id']}|edited_missense_cds|GENCODE_v49_CDS"
        )
        if row["context_id"] != expected_context_id:
            raise ValueError(f"Editing S2 context_id drift at row {row_number}")
        fixed = {
            "source_id": SOURCE_ID,
            "genome_build": GENOME_BUILD,
            "annotation_version": ANNOTATION_VERSION,
            "context_type": "edited_missense_cds",
            "projection_model": "GENCODE_v49_CDS",
            "reading_frame": "0",
            "transcript_consequence": "missense",
            "context_qc_status": "pass",
        }
        drift = [field for field, value in fixed.items() if row[field] != value]
        if drift:
            raise ValueError(f"Editing S2 biological identity drift at row {row_number}: {drift}")

        position = _integer(row, "position_1based", row_number)
        if position < 1 or row["strand"] not in {"+", "-"}:
            raise ValueError(f"Invalid Editing coordinate/strand at row {row_number}")
        expected_class = {
            ("A", "G", "+"): "A-to-I",
            ("T", "C", "-"): "A-to-I",
            ("C", "T", "+"): "C-to-U",
            ("G", "A", "-"): "C-to-U",
        }.get((row["ref"], row["alt"], row["strand"]))
        if expected_class is None or row["editing_class"] != expected_class:
            raise ValueError(f"Editing class/strand drift at row {row_number}")
        complement = str.maketrans("ACGT", "TGCA")
        expected_transcript = tuple(
            row[field] if row["strand"] == "+" else row[field].translate(complement)
            for field in ("ref", "alt")
        )
        expected_academic = (
            f"{row['gene_symbol']} {row['chromosome']}:{position} "
            f"{row['ref']}>{row['alt']} ({row['strand']})"
        )
        if (
            (row["genomic_ref"], row["genomic_alt"]) != (row["ref"], row["alt"])
            or (row["transcript_ref"], row["transcript_alt"]) != expected_transcript
            or row["academic_id"] != expected_academic
        ):
            raise ValueError(f"Editing genomic/transcript orientation mismatch at row {row_number}")

        expected_event = (
            f"{row['gene_symbol']}|{row['genome_build']}|{row['chromosome']}|"
            f"{position}|{row['ref']}>{row['alt']}|{row['strand']}"
        )
        if row["editing_site_id"] != expected_event or row["event_id"] != expected_event:
            raise ValueError(f"Editing event identity drift at row {row_number}")

        changed = _integer(row, "changed_aa_position_1based", row_number)
        changed_start = _integer(row, "changed_region_start_aa_1based", row_number)
        changed_end = _integer(row, "changed_region_end_aa_1based", row_number)
        orf_start = _integer(row, "orf_start_aa_1based", row_number)
        orf_end = _integer(row, "orf_end_aa_1based", row_number)
        if changed != changed_start or changed != changed_end:
            raise ValueError(f"Editing S3 requires one altered residue at row {row_number}")
        if orf_start != 1 or not orf_start <= changed <= orf_end:
            raise ValueError(f"Editing S2 ORF boundary drift at row {row_number}")
        cds_position = _integer(row, "cds_position_1based", row_number)
        codon_position = _integer(row, "cds_codon_position_0based", row_number)
        if (cds_position - 1) // 3 + 1 != changed or (cds_position - 1) % 3 != codon_position:
            raise ValueError(f"Editing CDS/AA coordinate drift at row {row_number}")

        wt_protein = row["reference_sequence"].strip().upper()
        mutant_protein = row["altered_sequence"].strip().upper()
        wt_cds = row["wt_coding_sequence"].strip().upper()
        mutant_cds = row["altered_coding_sequence"].strip().upper()
        if not wt_protein or not mutant_protein or not wt_cds or not mutant_cds:
            raise ValueError(f"Blank Editing sequence at row {row_number}")
        if set(wt_protein) - ALLOWED_AA or set(mutant_protein) - ALLOWED_AA:
            raise ValueError(f"Stop or ambiguous amino acid in Editing context row {row_number}")
        if set(wt_cds) - ALLOWED_NT or set(mutant_cds) - ALLOWED_NT:
            raise ValueError(f"Non-ACGT nucleotide in Editing context row {row_number}")
        if (
            len(wt_protein) != len(mutant_protein)
            or len(wt_cds) != len(mutant_cds)
            or len(wt_cds) != len(wt_protein) * 3
            or orf_end != len(mutant_protein)
        ):
            raise ValueError(f"Editing context sequence lengths do not close at row {row_number}")
        expected_protein_change = f"p.{row['wt_aa']}{changed}{row['mutant_aa']}"
        if (
            row["protein_change"] != expected_protein_change
            or row["hgvsp"] != expected_protein_change
            or wt_protein[changed - 1] != row["wt_aa"]
            or mutant_protein[changed - 1] != row["mutant_aa"]
        ):
            raise ValueError(f"Editing protein identity drift at row {row_number}")

        n_positive = _integer(row, "n_positive", row_number)
        n_evaluable = _integer(row, "n_evaluable", row_number)
        frequency = _number(row, "frequency", row_number)
        if not 0 <= n_positive <= n_evaluable or n_evaluable <= 0:
            raise ValueError(
                f"Invalid Editing frequency counts at row {row_number}: {n_positive}/{n_evaluable}"
            )
        if not math.isclose(
            frequency,
            n_positive / n_evaluable,
            rel_tol=0.0,
            abs_tol=1e-12,
        ):
            raise ValueError(f"Editing frequency does not close at row {row_number}")

        n_expression_evaluable = _integer(row, "n_expression_evaluable", row_number)
        n_expression_resolved = _integer(row, "n_expression_tpm_resolved", row_number)
        n_expression_positive = _integer(row, "n_expression_positive", row_number)
        if not (0 <= n_expression_positive <= n_expression_resolved <= n_expression_evaluable):
            raise ValueError(f"Invalid Editing expression counts at row {row_number}")
    return rows


def load_inputs(
    root: Path,
) -> tuple[list[dict[str, str]], tuple[int, ...], tuple[int, ...], dict[str, Path]]:
    paths = input_paths(root)
    contexts = validate_contexts(read_tsv(paths["s2_context"], CONTEXT_COLUMNS))
    hla_i_lengths = HLA_I_LENGTHS
    hla_ii_lengths = HLA_II_INTERFACE_LENGTHS
    return contexts, hla_i_lengths, hla_ii_lengths, paths
