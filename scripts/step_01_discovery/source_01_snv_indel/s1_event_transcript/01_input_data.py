# Biological logic | SNVs and indels | S1 Event and transcript interpretation
# Require a completed S0 and consistent variant, transcript mapping and event membership keys.
# Resolve the gene-level localization input separately.
# A valid protein change may have several supporting variants or transcripts, each of which must
# retain its own lineage.

"""Load and validate the SNV/INDEL S1 event-transcript inputs."""

from __future__ import annotations

import csv
import json
import os
from collections import defaultdict
from datetime import date
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S1"
UPSTREAM_STAGE_ID = "S0"
SOURCE_IDS = ("SNV", "INDEL")
SUPPORTED_GENOME_BUILDS = ("GRCh37", "GRCh38")

PROJECT_ROOT_ENV = "SNV_INDEL_PROJECT_ROOT"
S0_ROOT_ENV = "SNV_INDEL_S0_OUTPUT_ROOT"
S1_ROOT_ENV = "SNV_INDEL_S1_OUTPUT_ROOT"
LOCALIZATION_ENV = "SNV_INDEL_SUBCELLULAR_LOCATION_TSV"

S0_ROOT_REL = Path("02_publication_mainline/01_SNV_INDEL/02_output/00_event_frequency")
S1_ROOT_REL = Path("02_publication_mainline/01_SNV_INDEL/02_output/01_event_transcript")
SUBCELLULAR_LOCATION_DEFAULT = Path(
    "/opt/gcneo/data/refdata/Uniprot/uniprotkb_human_reviewed_subcellular_location.tsv"
)
# =============================================================================


VARIANT_COLUMNS = (
    "source_id",
    "variant_id",
    "genome_build",
    "chromosome",
    "position_1based",
    "ref",
    "alt",
    "variant_type",
    "variant_subtype",
    "variant_normalization_status",
    "supporting_source_databases",
    "source_record_count",
)
MAP_COLUMNS = (
    "source_id",
    "variant_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "variant_consequence",
    "transcript_symbol",
    "transcript_id",
    "transcript_id_base",
    "transcript_id_source",
    "transcript_selection",
    "hgvsc",
    "hgvsp",
    "supporting_source_databases",
    "source_record_count",
)
MEMBERSHIP_COLUMNS = (
    "source_id",
    "source_gene_symbols",
    "source_event_ids",
    "gene_id",
    "gene_symbol",
    "gene_identity_statuses",
    "event_id",
    "protein_change",
    "shared_public_threshold",
    "max_protein_event_frequency",
    "qualifying_cohort_ids",
    "shared_public_status",
    "peptide_eligibility_status",
    "peptide_eligibility_reason",
)
LOCALIZATION_COLUMNS = (
    "gene_symbol",
    "uniprot_accession",
    "protein_name",
    "localization_term",
    "annotation_source",
    "annotation_version",
    "annotation_evidence",
    "annotation_scope",
    "retrieval_date",
)
LOCALIZATION_REQUIRED_COLUMNS = tuple(
    column for column in LOCALIZATION_COLUMNS if column != "protein_name"
)

VARIANT_KEY = ("source_id", "variant_id")
MAP_KEY = ("source_id", "event_id", "variant_id", "transcript_id")
MEMBERSHIP_KEY = ("source_id", "event_id")


def project_root() -> Path:
    """Resolve the 02_project root independently of the working directory."""
    default = Path(__file__).resolve().parents[4]
    return Path(os.environ.get(PROJECT_ROOT_ENV, str(default))).resolve()


def input_root(root: Path) -> Path:
    return Path(os.environ.get(S0_ROOT_ENV, str(root / S0_ROOT_REL))).resolve()


def output_root(root: Path) -> Path:
    return Path(os.environ.get(S1_ROOT_ENV, str(root / S1_ROOT_REL))).resolve()


def resolve_localization_path() -> Path:
    """Resolve the frozen reviewed-human localization table."""
    path = Path(os.environ.get(LOCALIZATION_ENV, str(SUBCELLULAR_LOCATION_DEFAULT))).expanduser()
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty runtime file for {LOCALIZATION_ENV}: {path}")
    if path.suffix.lower() != ".tsv":
        raise ValueError(f"Unexpected file type for {LOCALIZATION_ENV}: {path}")
    return path.resolve()


def require_file(path: Path, label: str) -> Path:
    """Require one non-empty ordinary file."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")
    return path


def require_upstream_complete(stage_root: Path) -> dict[str, object]:
    """Require S0 complete/pass without manifest, hash or seal validation."""
    stage_root = Path(stage_root)
    conflicts = [
        marker.name
        for marker in (stage_root / ".running", stage_root / ".failed")
        if marker.exists()
    ]
    if conflicts:
        raise RuntimeError(f"Upstream S0 has incomplete/failure markers: {stage_root};{conflicts}")
    done_path = require_file(stage_root / ".done", "S0 completion marker")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        payload.get("stage_id") != UPSTREAM_STAGE_ID
        or payload.get("status") != "complete"
        or payload.get("blocking_qc_status") != "pass"
        or not str(payload.get("run_id", "")).strip()
    ):
        raise ValueError(f"Invalid S0 completion marker: {done_path}")
    return payload


def read_tsv(
    path: Path,
    expected_columns: tuple[str, ...],
) -> list[dict[str, str]]:
    """Read one strict UTF-8 TSV with an exact declared schema."""
    path = require_file(path, "TSV")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = tuple(reader.fieldnames or ())
        if fields != expected_columns:
            raise ValueError(
                f"SNV/INDEL S1 input schema drift: {path};"
                f"observed={fields};expected={expected_columns}"
            )
        rows: list[dict[str, str]] = []
        for row_number, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"TSV row width differs from header: {path}:{row_number}")
            rows.append(row)
    return rows


def _nonblank_key(
    row: dict[str, str], key_fields: tuple[str, ...], label: str, row_number: int
) -> tuple[str, ...]:
    key = tuple(str(row[field]).strip() for field in key_fields)
    if any(not value for value in key):
        raise ValueError(f"Blank {label} key at row {row_number}: {key}")
    return key


def _require_unique(
    rows: list[dict[str, str]], key_fields: tuple[str, ...], label: str
) -> dict[tuple[str, ...], dict[str, str]]:
    index: dict[tuple[str, ...], dict[str, str]] = {}
    for row_number, row in enumerate(rows, start=2):
        key = _nonblank_key(row, key_fields, label, row_number)
        if key in index:
            raise ValueError(f"Duplicate {label} key at row {row_number}: {key}")
        index[key] = row
    return index


def _positive_integer(value: str, field: str, row_number: int) -> int:
    try:
        parsed = int(value)
    except ValueError as error:
        raise ValueError(f"Invalid {field} at row {row_number}: {value}") from error
    if parsed <= 0 or str(parsed) != value:
        raise ValueError(f"Invalid {field} at row {row_number}: {value}")
    return parsed


def validate_source_tables(
    variants: list[dict[str, str]],
    mapping: list[dict[str, str]],
    membership: list[dict[str, str]],
) -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
]:
    """Validate S0 keys and lineage before applying peptide eligibility."""
    if not variants or not mapping or not membership:
        raise ValueError("SNV/INDEL S1 requires non-empty variant, mapping and membership tables")

    variant_index = _require_unique(variants, VARIANT_KEY, "S0 variant")
    membership_index = _require_unique(membership, MEMBERSHIP_KEY, "S0 event membership")
    _require_unique(mapping, MAP_KEY, "S0 variant-event-transcript")

    for row_number, row in enumerate(variants, start=2):
        if row["source_id"] not in SOURCE_IDS:
            raise ValueError(
                f"Unexpected source_id at S0 variant row {row_number}: {row['source_id']}"
            )
        if row["genome_build"] not in SUPPORTED_GENOME_BUILDS:
            raise ValueError(
                f"Unsupported genome_build at S0 variant row {row_number}: {row['genome_build']}"
            )
        for field in ("chromosome", "ref", "alt"):
            if not row[field].strip():
                raise ValueError(f"Blank {field} at S0 variant row {row_number}")
        _positive_integer(row["position_1based"], "position_1based", row_number)

    allowed_membership = {"included", "excluded"}
    for row_number, row in enumerate(membership, start=2):
        if row["source_id"] not in SOURCE_IDS:
            raise ValueError(
                f"Unexpected source_id at S0 membership row {row_number}: {row['source_id']}"
            )
        status = row["peptide_eligibility_status"]
        if status not in allowed_membership:
            raise ValueError(f"Unexpected peptide_eligibility_status at row {row_number}: {status}")
        if status == "included":
            blank = [
                field
                for field in ("gene_id", "gene_symbol", "protein_change")
                if not row[field].strip()
            ]
            if blank:
                raise ValueError(
                    f"Blank required included S0 membership fields at row {row_number}: {blank}"
                )

    required_mapping_fields = (
        "source_gene_symbol",
        "source_event_id",
        "gene_id",
        "gene_symbol",
        "gene_identity_source",
        "gene_identity_status",
        "protein_change",
        "variant_consequence",
        "transcript_symbol",
        "transcript_id_base",
        "transcript_selection",
        "hgvsc",
        "hgvsp",
        "supporting_source_databases",
        "source_record_count",
    )
    mapped_event_keys: set[tuple[str, str]] = set()
    for row_number, row in enumerate(mapping, start=2):
        if row["source_id"] not in SOURCE_IDS:
            raise ValueError(
                f"Unexpected source_id at S0 mapping row {row_number}: {row['source_id']}"
            )
        blank = [field for field in required_mapping_fields if not row[field].strip()]
        if blank:
            raise ValueError(f"Blank required S0 mapping fields at row {row_number}: {blank}")
        variant_key = (row["source_id"], row["variant_id"])
        event_key = (row["source_id"], row["event_id"])
        if variant_key not in variant_index:
            raise ValueError(f"S0 mapping has no variant parent at row {row_number}: {variant_key}")
        if event_key not in membership_index:
            raise ValueError(
                f"S0 mapping has no event-membership parent at row {row_number}: {event_key}"
            )
        event_parent = membership_index[event_key]
        if event_parent["peptide_eligibility_status"] == "included":
            conflicts = [
                field
                for field in ("gene_symbol", "protein_change")
                if row[field] != event_parent[field]
            ]
            if row["gene_id"].split(".", 1)[0] != event_parent["gene_id"].split(".", 1)[0]:
                conflicts.append("gene_id_stable")
            if conflicts:
                raise ValueError(
                    "S0 mapping and event membership disagree at row "
                    f"{row_number}: {event_key};fields={conflicts}"
                )
        transcript_base = row["transcript_id"].split(".", 1)[0]
        if transcript_base != row["transcript_id_base"]:
            raise ValueError(
                f"S0 transcript base mismatch at row {row_number}: "
                f"{row['transcript_id']} vs {row['transcript_id_base']}"
            )
        _positive_integer(row["source_record_count"], "source_record_count", row_number)
        mapped_event_keys.add(event_key)

    included_event_keys = {
        key
        for key, row in membership_index.items()
        if row["peptide_eligibility_status"] == "included"
    }
    missing_mapping = sorted(included_event_keys - mapped_event_keys)
    if missing_mapping:
        raise ValueError(
            f"Included S0 events have no selected transcript mapping: {missing_mapping[:10]}"
        )
    return variants, mapping, membership


def index_gene_localizations(
    rows: list[dict[str, str]],
) -> tuple[dict[str, list[dict[str, str]]], dict[str, str]]:
    """Validate and index one frozen reviewed-human gene-level resource."""
    if not rows:
        raise ValueError("Subcellular-location resource is empty")
    index: dict[str, list[dict[str, str]]] = defaultdict(list)
    seen: set[tuple[str, ...]] = set()
    for row_number, raw_row in enumerate(rows, start=2):
        missing = [column for column in LOCALIZATION_REQUIRED_COLUMNS if column not in raw_row]
        if missing:
            raise ValueError(
                "Subcellular-location row is missing required fields at row "
                f"{row_number}: {missing}"
            )
        row = {column: str(raw_row.get(column, "")).strip() for column in LOCALIZATION_COLUMNS}
        blank = [column for column in LOCALIZATION_REQUIRED_COLUMNS if not row[column]]
        if blank:
            raise ValueError(
                f"Blank required subcellular-location fields at row {row_number}: {blank}"
            )
        if row["annotation_scope"] != "reviewed_gene_level":
            raise ValueError(
                "Subcellular-location annotation_scope must be reviewed_gene_level "
                f"at row {row_number}: {row['annotation_scope']}"
            )
        try:
            parsed_date = date.fromisoformat(row["retrieval_date"])
        except ValueError as error:
            raise ValueError(
                f"Invalid subcellular-location retrieval_date at row {row_number}: "
                f"{row['retrieval_date']}"
            ) from error
        if parsed_date.isoformat() != row["retrieval_date"]:
            raise ValueError(
                "Non-canonical subcellular-location retrieval_date at row "
                f"{row_number}: {row['retrieval_date']}"
            )
        key = (
            row["gene_symbol"].upper(),
            row["uniprot_accession"],
            row["localization_term"],
            row["annotation_source"],
            row["annotation_version"],
        )
        if key in seen:
            raise ValueError(
                "Duplicate gene-accession-location annotation in frozen resource "
                f"at row {row_number}: {key}"
            )
        seen.add(key)
        index[row["gene_symbol"].upper()].append(row)

    metadata: dict[str, str] = {}
    for field in ("annotation_source", "annotation_version", "retrieval_date"):
        values = sorted({row[field] for gene_rows in index.values() for row in gene_rows})
        if len(values) != 1:
            raise ValueError(f"Frozen subcellular-location resource must use one {field}: {values}")
        metadata[field] = values[0]
    return dict(index), metadata


def load_inputs(
    root: Path,
) -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    list[dict[str, str]],
    Path,
    dict[str, Path],
]:
    """Load the S0 bundle and frozen localization resource for S1."""
    s0_root = input_root(root)
    stage_root = output_root(root)
    require_upstream_complete(s0_root)
    localization_path = resolve_localization_path()
    input_paths = {
        "input_variant_master": s0_root / "01_variant_master.tsv",
        "input_variant_protein_event_map": (s0_root / "02_variant_protein_event_map.tsv"),
        "input_event_membership": s0_root / "04_event_membership.tsv",
        "input_bundle_done": s0_root / ".done",
        "subcellular_location_annotation": localization_path,
    }
    variants = read_tsv(input_paths["input_variant_master"], VARIANT_COLUMNS)
    mapping = read_tsv(input_paths["input_variant_protein_event_map"], MAP_COLUMNS)
    membership = read_tsv(input_paths["input_event_membership"], MEMBERSHIP_COLUMNS)
    localizations = read_tsv(input_paths["subcellular_location_annotation"], LOCALIZATION_COLUMNS)
    validate_source_tables(variants, mapping, membership)
    index_gene_localizations(localizations)
    return variants, mapping, membership, localizations, stage_root, input_paths
