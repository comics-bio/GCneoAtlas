# Biological logic | RNA editing | S4 Reference and risk assessment
# Validate each edited HLA-I occurrence against its paired sequence, altered position
# and source coding context.
# Resolve the configured human protein references before searching.
# A missing proteome cannot be treated as evidence that a peptide is novel.

"""Read and validate Editing S4 peptide and human-proteome inputs.

One S3 input row is one HLA-I peptide occurrence from one RNA-editing event,
one exact versioned transcript and one peptide position. S4 admits the stable
S3 table directly and does not use an upstream content hash or completion seal.
"""

from __future__ import annotations

import csv
import gzip
import math
import os
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S4"
GENOME_BUILD = "GRCh38"
ANNOTATION_VERSION = "GENCODE_v49"
HLA_I_LENGTHS = (8, 9, 10, 11)
ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALLOWED_NT = frozenset("ACGT")

PROJECT_ROOT_ENV = "EDITING_PROJECT_ROOT"
S3_ROOT_ENV = "EDITING_S3_OUTPUT_ROOT"
S4_ROOT_ENV = "EDITING_S4_OUTPUT_ROOT"
UNIPROT_FASTA_ENV = "EDITING_UNIPROT_FASTA"
UNIPROT_ISOFORMS_FASTA_ENV = "EDITING_UNIPROT_ISOFORMS_FASTA"

DEFAULT_UNIPROT_FASTA = Path("/opt/gcneo/data/refdata/Uniprot/UP000005640_9606.fasta")
DEFAULT_UNIPROT_ISOFORMS_FASTA = Path(
    "/opt/gcneo/data/refdata/Uniprot/UP000005640_9606_additional.fasta.gz"
)
# =============================================================================

STAGE_ROOT = Path(__file__).resolve().parent

OCCURRENCE_COLUMNS = (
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
    "hgvsc",
    "hgvsp",
    "protein_change",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "changed_aa_position_1based",
    "cohort_id",
    "n_positive",
    "n_evaluable",
    "frequency",
    "frequency_level",
    "deduplication_unit",
    "denominator_definition",
    "mhc_class",
    "peptide_id",
    "peptide_sequence",
    "peptide_coding_nt",
    "wt_control_peptide",
    "wt_control_coding_nt",
    "wt_control_policy",
    "wt_mut_aa_hamming_distance",
    "wt_mut_nt_hamming_distance",
    "wt_full_length_occurrence_count",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "contains_target_site",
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
    s3_root = Path(
        os.environ.get(
            S3_ROOT_ENV,
            str(mainline / "02_output" / "03_peptide"),
        )
    )
    return {
        "s3_occurrence": s3_root / "02_peptide_occurrence.tsv",
        "uniprot_canonical": Path(os.environ.get(UNIPROT_FASTA_ENV, str(DEFAULT_UNIPROT_FASTA))),
        "uniprot_isoforms": Path(
            os.environ.get(
                UNIPROT_ISOFORMS_FASTA_ENV,
                str(DEFAULT_UNIPROT_ISOFORMS_FASTA),
            )
        ),
    }


def output_root(root: Path) -> Path:
    default = mainline_root(root) / "02_output" / "04_risk_annotation"
    return Path(os.environ.get(S4_ROOT_ENV, str(default)))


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
                f"TSV schema differs from the Editing S4 contract: {path};"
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
            f"Invalid integer in Editing S3 occurrence row {row_number}: {field}"
        ) from error


def _number(row: dict[str, str], field: str, row_number: int) -> float:
    try:
        value = float(row[field])
    except ValueError as error:
        raise ValueError(
            f"Invalid number in Editing S3 occurrence row {row_number}: {field}"
        ) from error
    if not math.isfinite(value):
        raise ValueError(f"Non-finite number in Editing S3 occurrence row {row_number}: {field}")
    return value


def _translate(sequence: str) -> str:
    if len(sequence) % 3:
        raise ValueError("Editing S4 peptide coding sequence is not codon complete")
    return str(Seq(sequence).translate(to_stop=False))


def validate_occurrences(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Validate S3 row grain, lineage, coordinates and peptide round trips."""
    occurrence_seen: set[tuple[str, ...]] = set()
    membership_seen: set[tuple[str, ...]] = set()
    for row_number, row in enumerate(rows, start=2):
        occurrence_key = tuple(
            row[field]
            for field in (
                "source_id",
                "event_id",
                "transcript_id",
                "context_id",
                "peptide_id",
                "peptide_start_aa_1based",
                "peptide_end_aa_1based",
            )
        )
        membership_key = tuple(
            row[field]
            for field in (
                "source_id",
                "event_id",
                "transcript_id",
                "peptide_sequence",
            )
        )
        if any(not value.strip() for value in occurrence_key):
            raise ValueError(
                f"Blank Editing S3 occurrence key at row {row_number}: {occurrence_key}"
            )
        if occurrence_key in occurrence_seen:
            raise ValueError(
                f"Duplicate Editing S3 occurrence key at row {row_number}: {occurrence_key}"
            )
        if membership_key in membership_seen:
            raise ValueError(
                "Editing S4 membership grain would collapse multiple S3 rows at "
                f"row {row_number}: {membership_key}"
            )
        occurrence_seen.add(occurrence_key)
        membership_seen.add(membership_key)

        fixed = {
            "source_id": SOURCE_ID,
            "genome_build": GENOME_BUILD,
            "annotation_version": ANNOTATION_VERSION,
            "editing_direction_status": "supported_editing_substitution",
            "transcript_consequence": "missense",
            "context_type": "edited_missense_cds",
            "projection_model": "GENCODE_v49_CDS",
            "reading_frame": "0",
            "mhc_class": "HLA_I",
            "wt_control_policy": "same_transcript_pre_editing_reference_codon",
            "wt_mut_aa_hamming_distance": "1",
            "wt_mut_nt_hamming_distance": "1",
            "contains_target_site": "True",
        }
        drift = [field for field, expected in fixed.items() if row[field] != expected]
        if drift:
            raise ValueError(f"Editing S3 biological identity drift at row {row_number}: {drift}")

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
        if (
            row["editing_site_id"] != expected_event
            or row["event_id"] != expected_event
            or row["hgvsp"] != row["protein_change"]
        ):
            raise ValueError(f"Editing event/protein identity drift at row {row_number}")
        expected_context = (
            f"Editing|{row['event_id']}|{row['transcript_id']}|edited_missense_cds|GENCODE_v49_CDS"
        )
        if row["context_id"] != expected_context:
            raise ValueError(f"Editing context identity drift at row {row_number}")

        peptide = row["peptide_sequence"].strip().upper()
        wt_peptide = row["wt_control_peptide"].strip().upper()
        peptide_nt = row["peptide_coding_nt"].strip().upper()
        wt_nt = row["wt_control_coding_nt"].strip().upper()
        length = _integer(row, "peptide_length", row_number)
        start = _integer(row, "peptide_start_aa_1based", row_number)
        end = _integer(row, "peptide_end_aa_1based", row_number)
        changed = _integer(row, "changed_aa_position_1based", row_number)
        orf_start = _integer(row, "orf_start_aa_1based", row_number)
        orf_end = _integer(row, "orf_end_aa_1based", row_number)
        if length not in HLA_I_LENGTHS or len(peptide) != length:
            raise ValueError(f"Editing HLA-I peptide length drift at row {row_number}")
        if row["peptide_id"] != f"Editing|{peptide}":
            raise ValueError(f"Editing peptide_id drift at row {row_number}")
        if set(peptide) - ALLOWED_AA or set(wt_peptide) - ALLOWED_AA:
            raise ValueError(f"Invalid amino acid in Editing S3 row {row_number}")
        if set(peptide_nt) - ALLOWED_NT or set(wt_nt) - ALLOWED_NT:
            raise ValueError(f"Invalid nucleotide in Editing S3 row {row_number}")
        if (
            len(wt_peptide) != length
            or len(peptide_nt) != 3 * length
            or len(wt_nt) != 3 * length
            or _translate(peptide_nt) != peptide
            or _translate(wt_nt) != wt_peptide
        ):
            raise ValueError(f"Editing peptide AA/NT round trip failed at row {row_number}")
        if end - start + 1 != length or not orf_start <= start <= changed <= end <= orf_end:
            raise ValueError(f"Editing peptide coordinate drift at row {row_number}")
        if _integer(row, "wt_full_length_occurrence_count", row_number) < 0:
            raise ValueError(f"Negative WT occurrence count at row {row_number}")

        n_positive = _integer(row, "n_positive", row_number)
        n_evaluable = _integer(row, "n_evaluable", row_number)
        frequency = _number(row, "frequency", row_number)
        if n_evaluable <= 0 or not 0 <= n_positive <= n_evaluable:
            raise ValueError(f"Invalid Editing frequency counts at row {row_number}")
        if not math.isclose(
            frequency,
            n_positive / n_evaluable,
            rel_tol=0.0,
            abs_tol=1e-12,
        ):
            raise ValueError(f"Editing frequency does not close at row {row_number}")
    return rows


def load_proteome_records(
    paths: tuple[Path, ...],
) -> tuple[list[str], dict[str, int]]:
    """Load all configured FASTA records and reject conflicting accessions.

    Identical repeated records are retained to preserve the validated S4 output
    counts. Their accessions are still de-duplicated in the evidence string.
    """
    records: list[str] = []
    first_sequence: dict[str, str] = {}
    duplicate_identical = 0
    per_file_counts: list[int] = []
    for path in paths:
        path = require_file(path, "Editing self-risk proteome")
        opener = gzip.open if path.suffix == ".gz" else open
        count = 0
        with opener(path, "rt", encoding="utf-8") as handle:
            for record_number, record in enumerate(SeqIO.parse(handle, "fasta"), start=1):
                accession = str(record.id).strip()
                sequence = str(record.seq).strip().upper()
                if not accession or not sequence:
                    raise ValueError(f"Blank FASTA accession/sequence: {path}:{record_number}")
                previous = first_sequence.get(accession)
                if previous is not None:
                    if previous != sequence:
                        raise ValueError(
                            f"Conflicting sequence for repeated FASTA accession: {accession}"
                        )
                    duplicate_identical += 1
                else:
                    first_sequence[accession] = sequence
                records.append(f"{accession}\t{sequence}")
                count += 1
        if count == 0:
            raise ValueError(f"No FASTA records in Editing self-risk proteome: {path}")
        per_file_counts.append(count)
    stats = {
        "n_proteome_records": len(records),
        "n_unique_accessions": len(first_sequence),
        "n_identical_duplicate_records": duplicate_identical,
    }
    stats.update(
        {
            f"n_proteome_file_{index}_records": count
            for index, count in enumerate(per_file_counts, start=1)
        }
    )
    return records, stats


def load_inputs(
    root: Path,
) -> tuple[list[dict[str, str]], list[str], dict[str, Path], dict[str, int]]:
    paths = input_paths(root)
    occurrences = validate_occurrences(read_tsv(paths["s3_occurrence"], OCCURRENCE_COLUMNS))
    if not occurrences:
        require_file(paths["uniprot_canonical"], "Editing self-risk proteome")
        require_file(paths["uniprot_isoforms"], "Editing self-risk proteome")
        return occurrences, [], paths, {"n_proteome_records": 0}
    proteome, stats = load_proteome_records((paths["uniprot_canonical"], paths["uniprot_isoforms"]))
    return occurrences, proteome, paths, stats
