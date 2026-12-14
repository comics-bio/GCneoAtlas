# Biological logic | RNA editing | S2 Sequence reconstruction
# Admit only S1 missense rows with a consistent genomic allele, transcript identity, protein
# change and positive expression evidence.
# Check each transcript separately.
# The number of retained models for an event must not be used as its carrier count.

"""Read and validate the Editing S1 event-transcript input for S2.

One input row represents one admitted RNA-editing protein event on one exact
versioned GENCODE transcript.  S2 reads the stable table directly; it does not
read or validate an upstream package, manifest, checksum, or completion seal.
"""

from __future__ import annotations

import csv
import math
import os
import re
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
GENOME_BUILD = "GRCh38"
ANNOTATION_VERSION = "GENCODE_v49"
S1_ROOT_ENV = "EDITING_S1_OUTPUT_ROOT"
S2_ROOT_ENV = "EDITING_S2_OUTPUT_ROOT"
PROJECT_ROOT_ENV = "EDITING_PROJECT_ROOT"
GTF_ENV = "EDITING_GENCODE_GTF"
GENOME_FASTA_ENV = "EDITING_GRCH38_FASTA"
PROTEIN_FASTA_ENV = "EDITING_GENCODE_PROTEIN_FASTA"
GTF_DEFAULT = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.primary_assembly.annotation.gtf"
)
GENOME_FASTA_DEFAULT = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/GRCh38.primary_assembly.genome.fa"
)
PROTEIN_FASTA_DEFAULT = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.pc_translations.fa"
)
# =============================================================================

STAGE_ROOT = Path(__file__).resolve().parent
ENST_PATTERN = re.compile(r"^ENST\d+\.\d+$")
ENSG_PATTERN = re.compile(r"^ENSG\d+\.\d+$")
ENSP_PATTERN = re.compile(r"^ENSP\d+\.\d+$")
ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

S1_COLUMNS = (
    "source_id",
    "editing_site_id",
    "event_id",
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
    "cds_position_1based",
    "hgvsc",
    "hgvsp",
    "protein_change",
    "changed_aa_position_1based",
    "wt_aa",
    "mutant_aa",
    "reading_frame",
    "cds_codon_position_0based",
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
    s1_root = Path(os.environ.get(S1_ROOT_ENV, str(mainline / "02_output" / "01_event_transcript")))
    return {
        "s1_event_transcript": s1_root / "01_event_transcript_master.tsv",
        "gencode_gtf": Path(os.environ.get(GTF_ENV, str(GTF_DEFAULT))),
        "genome_fasta": Path(os.environ.get(GENOME_FASTA_ENV, str(GENOME_FASTA_DEFAULT))),
        "protein_fasta": Path(os.environ.get(PROTEIN_FASTA_ENV, str(PROTEIN_FASTA_DEFAULT))),
    }


def output_root(root: Path) -> Path:
    default = mainline_root(root) / "02_output" / "02_sequence_context"
    return Path(os.environ.get(S2_ROOT_ENV, str(default)))


def require_file(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")
    return path


def read_tsv(path: Path, expected_columns: tuple[str, ...] | None = None) -> list[dict[str, str]]:
    """Read one strict UTF-8 TSV with a unique fixed-width header."""
    path = require_file(path, "TSV")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = tuple(reader.fieldnames or ())
        if not fields or any(not field for field in fields):
            raise ValueError(f"TSV lacks a valid header: {path}")
        if len(fields) != len(set(fields)):
            raise ValueError(f"TSV has duplicate header fields: {path}")
        if expected_columns is not None and fields != tuple(expected_columns):
            raise ValueError(
                f"TSV schema differs from the S2 input contract: {path}; "
                f"observed={fields};expected={tuple(expected_columns)}"
            )
        rows: list[dict[str, str]] = []
        for row_number, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"TSV row width differs from its header: {path}:{row_number}")
            rows.append(row)
    return rows


def _integer(row: dict[str, str], field: str, row_number: int) -> int:
    try:
        value = int(row[field])
    except ValueError as error:
        raise ValueError(f"Invalid integer at S1 row {row_number}: {field}") from error
    return value


def _number(row: dict[str, str], field: str, row_number: int) -> float:
    try:
        value = float(row[field])
    except ValueError as error:
        raise ValueError(f"Invalid number at S1 row {row_number}: {field}") from error
    if not math.isfinite(value):
        raise ValueError(f"Non-finite number at S1 row {row_number}: {field}")
    return value


def _expected_editing_class(ref: str, alt: str, strand: str) -> str:
    return {
        ("A", "G", "+"): "A-to-I",
        ("T", "C", "-"): "A-to-I",
        ("C", "T", "+"): "C-to-U",
        ("G", "A", "-"): "C-to-U",
    }.get((ref, alt, strand), "other")


def validate_s1_events(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Validate S1 biological identity, denominators and event-transcript grain."""
    seen: set[tuple[str, str, str]] = set()
    for row_number, row in enumerate(rows, start=2):
        key = (row["source_id"], row["event_id"], row["transcript_id"])
        if any(not value.strip() for value in key):
            raise ValueError(f"Blank S1 event-transcript key at row {row_number}: {key}")
        if key in seen:
            raise ValueError(f"Duplicate S1 event-transcript key at row {row_number}: {key}")
        seen.add(key)

        required = (
            "editing_site_id",
            "gene_id",
            "gene_symbol",
            "protein_id",
            "chromosome",
            "ref",
            "alt",
            "strand",
            "editing_class",
            "hgvsc",
            "hgvsp",
            "protein_change",
            "cohort_id",
            "denominator_definition",
        )
        missing = [field for field in required if not row[field].strip()]
        if missing:
            raise ValueError(f"Blank S1 biological fields at row {row_number}: {missing}")
        if row["source_id"] != SOURCE_ID:
            raise ValueError(f"Unexpected S1 source at row {row_number}: {row['source_id']}")
        if not ENSG_PATTERN.fullmatch(row["gene_id"]):
            raise ValueError(f"S1 gene_id is not versioned ENSG at row {row_number}")
        if not ENST_PATTERN.fullmatch(row["transcript_id"]):
            raise ValueError(f"S1 transcript_id is not versioned ENST at row {row_number}")
        if not ENSP_PATTERN.fullmatch(row["protein_id"]):
            raise ValueError(f"S1 protein_id is not versioned ENSP at row {row_number}")

        position = _integer(row, "position_1based", row_number)
        cds_position = _integer(row, "cds_position_1based", row_number)
        aa_position = _integer(row, "changed_aa_position_1based", row_number)
        reading_frame = _integer(row, "reading_frame", row_number)
        codon_offset = _integer(row, "cds_codon_position_0based", row_number)
        if position < 1 or cds_position < 1 or aa_position < 1:
            raise ValueError(f"Non-positive S1 coordinate at row {row_number}")
        if reading_frame != 0 or codon_offset != (cds_position - 1) % 3:
            raise ValueError(f"Inconsistent S1 CDS frame at row {row_number}")
        if aa_position != (cds_position - 1) // 3 + 1:
            raise ValueError(f"Inconsistent S1 CDS/AA coordinate at row {row_number}")

        ref = row["ref"].upper()
        alt = row["alt"].upper()
        strand = row["strand"]
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
            raise ValueError(f"S1 event is not a single A/C/G/T substitution at row {row_number}")
        if ref == alt or strand not in {"+", "-"}:
            raise ValueError(f"Invalid S1 substitution/strand at row {row_number}")
        expected_class = _expected_editing_class(ref, alt, strand)
        if expected_class == "other" or row["editing_class"] != expected_class:
            raise ValueError(f"S1 editing class disagrees with alleles/strand at row {row_number}")
        if row["editing_direction_status"] != "supported_editing_substitution":
            raise ValueError(f"Unsupported S1 editing direction at row {row_number}")
        if row["transcript_consequence"] != "missense":
            raise ValueError(f"S2 only admits S1 missense events: row {row_number}")
        if row["genome_build"] != GENOME_BUILD or row["annotation_version"] != ANNOTATION_VERSION:
            raise ValueError(f"S1 reference version drift at row {row_number}")

        wt_aa = row["wt_aa"]
        mutant_aa = row["mutant_aa"]
        protein_change = f"p.{wt_aa}{aa_position}{mutant_aa}"
        expected_site_id = (
            f"{row['gene_symbol']}|{row['genome_build']}|{row['chromosome']}|"
            f"{position}|{ref}>{alt}|{strand}"
        )
        expected_event_id = expected_site_id
        complement = str.maketrans("ACGT", "TGCA")
        transcript_ref = ref if strand == "+" else ref.translate(complement)
        transcript_alt = alt if strand == "+" else alt.translate(complement)
        expected_hgvsc = f"c.{cds_position}{transcript_ref}>{transcript_alt}"
        if (
            wt_aa not in ALLOWED_AA
            or mutant_aa not in ALLOWED_AA
            or wt_aa == mutant_aa
            or row["editing_site_id"] != expected_site_id
            or row["event_id"] != expected_event_id
            or row["hgvsc"] != expected_hgvsc
            or row["protein_change"] != protein_change
            or row["hgvsp"] != protein_change
        ):
            raise ValueError(f"Invalid S1 missense protein change at row {row_number}")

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

        expression_evaluable = _integer(row, "n_expression_evaluable", row_number)
        expression_resolved = _integer(row, "n_expression_tpm_resolved", row_number)
        expression_positive = _integer(row, "n_expression_positive", row_number)
        expression_threshold = _number(row, "expression_threshold_tpm", row_number)
        if not 0 <= expression_positive <= expression_resolved <= expression_evaluable:
            raise ValueError(f"Invalid S1 expression counts at row {row_number}")
        if expression_positive < 1 or expression_threshold < 0:
            raise ValueError(f"S1 expression admission is inconsistent at row {row_number}")
        if row["expression_status"] != "expression_supported":
            raise ValueError(f"Unexpected S1 expression status at row {row_number}")
        if row["recurrently_expressed_transcript"] not in {"True", "False"}:
            raise ValueError(f"Invalid recurrent-expression flag at row {row_number}")

        n_positive = _integer(row, "n_positive", row_number)
        n_evaluable = _integer(row, "n_evaluable", row_number)
        frequency = _number(row, "frequency", row_number)
        if n_evaluable < 1 or not 0 <= n_positive <= n_evaluable:
            raise ValueError(f"Invalid S1 recurrence counts at row {row_number}")
        if not math.isclose(frequency, n_positive / n_evaluable, rel_tol=0.0, abs_tol=1e-15):
            raise ValueError(
                f"S1 frequency disagrees with numerator/denominator at row {row_number}"
            )
        if (
            row["frequency_level"] != "patient"
            or row["deduplication_unit"] != "patient_union_with_explicit_source_lineage"
        ):
            raise ValueError(f"Unexpected S1 frequency grain at row {row_number}")
    return rows


def load_inputs(root: Path) -> tuple[list[dict[str, str]], dict[str, Path]]:
    paths = input_paths(root)
    events = read_tsv(paths["s1_event_transcript"], S1_COLUMNS)
    validate_s1_events(events)
    require_file(paths["gencode_gtf"], "GENCODE v49 GTF")
    require_file(paths["genome_fasta"], "GRCh38 FASTA")
    require_file(Path(str(paths["genome_fasta"]) + ".fai"), "GRCh38 FASTA index")
    require_file(paths["protein_fasta"], "GENCODE v49 protein FASTA")
    return events, paths
