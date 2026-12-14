# Biological logic | SNVs and indels | S2 Sequence reconstruction
# Match every S1 allele to its own GRCh37 or GRCh38 reference bundle, including the corresponding
# GENCODE v49 annotation and sequences.
# Check identifiers and required reference files before projection.
# Mixing the two builds can create spurious coding mismatches.

"""Resolve and validate SNV/INDEL S2 inputs and reference bundles."""

from __future__ import annotations

import csv
import json
import os
from dataclasses import dataclass
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
SOURCE_IDS = ("SNV", "INDEL")
SUPPORTED_GENOME_BUILDS = ("GRCh37", "GRCh38")
UPSTREAM_STAGE_ID = "S1"
PROJECT_ROOT_ENV = "SNV_INDEL_PROJECT_ROOT"
S1_ROOT_ENV = "SNV_INDEL_S1_OUTPUT_ROOT"
S2_ROOT_ENV = "SNV_INDEL_S2_OUTPUT_ROOT"
S1_ROOT_REL = Path("02_publication_mainline/01_SNV_INDEL/02_output/01_event_transcript")
OUTPUT_ROOT_REL = Path("02_publication_mainline/01_SNV_INDEL/02_output/02_sequence_context")
REFERENCE_ROOT_DEFAULT = Path("/opt/gcneo/data/refdata/gencode_ref_v49")
# =============================================================================


S1_COLUMNS = (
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
    "chromosome",
    "position_1based",
    "ref",
    "alt",
    "variant_consequence",
    "transcript_symbol",
    "transcript_id",
    "transcript_id_base",
    "transcript_id_source",
    "transcript_selection",
    "hgvsc",
    "hgvsp",
    "subcellular_location",
    "subcellular_location_status",
    "supporting_source_databases",
    "source_record_count",
)


@dataclass(frozen=True)
class ReferenceBundle:
    """One assembly-matched GENCODE genome/annotation/protein bundle."""

    bundle_id: str
    genome_build: str
    annotation_version: str
    root: Path
    genome_fasta_name: str
    gtf_name: str
    transcript_fasta_name: str
    protein_fasta_name: str

    @property
    def genome_fasta(self) -> Path:
        return self.root / self.genome_fasta_name

    @property
    def genome_fasta_index(self) -> Path:
        return Path(f"{self.genome_fasta}.fai")

    @property
    def gtf(self) -> Path:
        return self.root / self.gtf_name

    @property
    def transcript_fasta(self) -> Path:
        return self.root / self.transcript_fasta_name

    @property
    def protein_fasta(self) -> Path:
        return self.root / self.protein_fasta_name

    def validate(self, require_fasta_index: bool = True) -> "ReferenceBundle":
        """Require a complete, correctly labelled reference bundle."""
        if self.genome_build not in SUPPORTED_GENOME_BUILDS:
            raise ValueError(f"Unsupported reference genome build: {self.genome_build}")
        required = [
            self.genome_fasta,
            self.gtf,
            self.transcript_fasta,
            self.protein_fasta,
        ]
        if require_fasta_index:
            required.append(self.genome_fasta_index)
        missing = [path for path in required if not path.is_file() or path.stat().st_size == 0]
        if missing:
            raise FileNotFoundError(
                f"Incomplete reference bundle {self.bundle_id}: "
                + ", ".join(str(path) for path in missing)
            )
        with self.genome_fasta.open("r", encoding="ascii") as handle:
            first_header = handle.readline().strip()
        if not first_header.startswith(">chr"):
            raise ValueError(
                f"Reference bundle {self.bundle_id} does not use expected chr "
                f"contigs: {first_header[:80]}"
            )
        first_gtf_record = ""
        with self.gtf.open("r", encoding="utf-8") as handle:
            for line in handle:
                if line and not line.startswith("#"):
                    first_gtf_record = line.rstrip("\n")
                    break
        if len(first_gtf_record.split("\t")) != 9:
            raise ValueError(f"Malformed GTF in reference bundle {self.bundle_id}: {self.gtf}")
        return self


def project_root() -> Path:
    """Resolve the 02_project root independently of the current directory."""
    default = Path(__file__).resolve().parents[4]
    return Path(os.environ.get(PROJECT_ROOT_ENV, str(default))).resolve()


def input_root(root: Path) -> Path:
    return Path(os.environ.get(S1_ROOT_ENV, str(root / S1_ROOT_REL))).resolve()


def output_root(root: Path) -> Path:
    return Path(os.environ.get(S2_ROOT_ENV, str(root / OUTPUT_ROOT_REL))).resolve()


def _reference_root(default: Path, environment_key: str) -> Path:
    return Path(os.environ.get(environment_key, str(default))).expanduser().resolve()


def load_reference_bundles(
    require_fasta_index: bool = True,
) -> dict[str, ReferenceBundle]:
    """Load the approved GRCh37/GRCh38 GENCODE v49 bundles."""
    grch38_root = _reference_root(REFERENCE_ROOT_DEFAULT, "SNV_INDEL_GRCH38_REFERENCE_DIR")
    grch37_root = _reference_root(
        REFERENCE_ROOT_DEFAULT / "GRCh37_mapping",
        "SNV_INDEL_GRCH37_REFERENCE_DIR",
    )
    bundles = {
        "GRCh38": ReferenceBundle(
            "GRCh38.p14_GENCODE_v49",
            "GRCh38",
            "GENCODE_v49",
            grch38_root,
            "GRCh38.primary_assembly.genome.fa",
            "gencode.v49.primary_assembly.annotation.gtf",
            "gencode.v49.transcripts.fa",
            "gencode.v49.pc_translations.fa",
        ),
        "GRCh37": ReferenceBundle(
            "GRCh37.p13_GENCODE_v49lift37",
            "GRCh37",
            "GENCODE_v49lift37",
            grch37_root,
            "GRCh37.primary_assembly.genome.fa",
            "gencode.v49lift37.annotation.gtf",
            "gencode.v49lift37.transcripts.fa",
            "gencode.v49lift37.pc_translations.fa",
        ),
    }
    return {
        build: bundle.validate(require_fasta_index=require_fasta_index)
        for build, bundle in bundles.items()
    }


def translation_table_for_contig(contig: object) -> int:
    """Use the vertebrate mitochondrial code for chrM/MT only."""
    normalized = str(contig or "").strip().upper().removeprefix("CHR")
    return 2 if normalized in {"M", "MT"} else 1


def require_file(path: Path, label: str) -> Path:
    """Require one non-empty ordinary file."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")
    return path


def require_upstream_complete(stage_root: Path) -> dict[str, object]:
    """Require S1 completion without hash, manifest or seal validation."""
    stage_root = Path(stage_root)
    conflicts = [
        marker.name
        for marker in (stage_root / ".running", stage_root / ".failed")
        if marker.exists()
    ]
    if conflicts:
        raise RuntimeError(f"Upstream S1 has incomplete/failure markers: {stage_root};{conflicts}")
    done_path = require_file(stage_root / ".done", "S1 completion marker")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        payload.get("stage_id") != UPSTREAM_STAGE_ID
        or payload.get("status") != "complete"
        or payload.get("blocking_qc_status") != "pass"
        or not str(payload.get("run_id", "")).strip()
    ):
        raise ValueError(f"Invalid S1 completion marker: {done_path}")
    return payload


def read_tsv(path: Path, expected_columns: tuple[str, ...] | None = None) -> list[dict[str, str]]:
    """Read one strict UTF-8 TSV and optionally require its exact schema."""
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
                f"SNV/INDEL S2 input schema drift: {path};"
                f"observed={fields};expected={expected_columns}"
            )
        rows: list[dict[str, str]] = []
        for row_number, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"TSV row width differs from header: {path}:{row_number}")
            rows.append(row)
    return rows


def validate_s1_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Validate the event-variant-transcript grain consumed by S2."""
    if not rows:
        raise ValueError("SNV/INDEL S2 has no S1 event-transcript rows")
    seen: set[tuple[str, str, str, str]] = set()
    for row_number, row in enumerate(rows, start=2):
        key = (
            row["source_id"],
            row["event_id"],
            row["variant_id"],
            row["transcript_id"],
        )
        if any(not value.strip() for value in key):
            raise ValueError(f"Blank S1 lineage at row {row_number}: {key}")
        if key in seen:
            raise ValueError(f"Duplicate S1 lineage at row {row_number}: {key}")
        seen.add(key)
        if row["source_id"] not in SOURCE_IDS:
            raise ValueError(f"Unexpected source_id at S1 row {row_number}: {row['source_id']}")
        if row["genome_build"] not in SUPPORTED_GENOME_BUILDS:
            raise ValueError(
                f"Unsupported genome_build at S1 row {row_number}: {row['genome_build']}"
            )
        for field in (
            "gene_id",
            "gene_symbol",
            "protein_change",
            "chromosome",
            "hgvsc",
            "hgvsp",
        ):
            if not row[field].strip():
                raise ValueError(f"Blank {field} at S1 row {row_number}")
        transcript_base = row["transcript_id"].split(".", 1)[0]
        if transcript_base != row["transcript_id_base"]:
            raise ValueError(
                f"S1 transcript base mismatch at row {row_number}: "
                f"{row['transcript_id']} vs {row['transcript_id_base']}"
            )
    return rows


def load_inputs(
    root: Path,
) -> tuple[
    list[dict[str, str]],
    dict[str, ReferenceBundle],
    Path,
    Path,
    dict[str, Path],
]:
    """Load S1 and both reference bundles for one S2 execution."""
    s1_root = input_root(root)
    stage_root = output_root(root)
    require_upstream_complete(s1_root)
    s1_path = s1_root / "01_event_transcript_master.tsv"
    rows = validate_s1_rows(read_tsv(s1_path, S1_COLUMNS))
    bundles = load_reference_bundles(require_fasta_index=True)
    inputs = {
        "s1_event_transcript_master": s1_path,
        "s1_done": s1_root / ".done",
    }
    for build, bundle in bundles.items():
        inputs[f"{build}_gencode_gtf"] = bundle.gtf
        inputs[f"{build}_genome_fasta"] = bundle.genome_fasta
        inputs[f"{build}_genome_fasta_index"] = bundle.genome_fasta_index
        inputs[f"{build}_protein_fasta"] = bundle.protein_fasta
    return rows, bundles, s1_root, stage_root, inputs
