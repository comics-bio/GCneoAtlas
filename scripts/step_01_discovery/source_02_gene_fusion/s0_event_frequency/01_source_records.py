# Biological logic | Gene fusions | S0 Event frequency
# Define each GRCh38 fusion by the ordered 5′ and 3′ partners, one-based breakpoints
# and caller strand information.
# Link each eligible sample to its patient within the correct study.
# Keep the gene strand distinct from the strand of the fusion product.

"""Fusion S0 input admission, event identity and patient lineage.

These functions are the source-specific subset retained from the reviewed
Fusion source-standardization implementation. This numbered script is the
single source of truth for S0 caller admission and the source-record rules
reused by Fusion preflight/S1.
"""

from __future__ import annotations

import hashlib
import re
import sys
from pathlib import Path

import pandas as pd

STAGE_ROOT = Path(__file__).resolve().parent
SOURCE_ROOT = STAGE_ROOT.parent
PROJECT_ROOT = SOURCE_ROOT.parents[2]
PUBLICATION_ROOT = PROJECT_ROOT / "02_publication_mainline" / "02_fusion"
PATIENT_MAPPING_ROOT = PROJECT_ROOT / "data" / "processed" / "02_fusion_patient_mapping"
PATIENT_MAPPING_SUFFIX = "_sample_to_patient.tsv"
if str(STAGE_ROOT) not in sys.path:
    sys.path.insert(0, str(STAGE_ROOT))

from readable_keys import format_fusion_event_id, normalize_gene_symbol  # noqa: E402

NUMERIC_GENE_SUFFIX = re.compile(r"\(\d+\)$")
MISSING_ANNOTATION_VALUES = frozenset({"", ".", "na", "nan", "none"})
BREAKPOINT_PATTERN = re.compile(r"^chr([0-9]+|X|Y|M|MT):(\d+)$", re.I)
EVENT_REQUIRED_COLUMNS = frozenset(
    {
        "sample_id",
        "fusion_id",
        "gene1",
        "gene2",
        "breakpoint1",
        "breakpoint2",
        "strand1(gene/fusion)",
        "strand2(gene/fusion)",
        "transcript_id1",
        "transcript_id2",
        "site1",
        "site2",
        "gene_id1",
        "gene_id2",
    }
)
EVENT_ANALYTICAL_KEY = ("sample_id", "fusion_id")


def stable_id(prefix: str, *parts: object) -> str:
    """Return a deterministic identifier independent of row order."""
    payload = "\x1f".join(str(part) for part in parts)
    return f"{prefix}_{hashlib.sha256(payload.encode('utf-8')).hexdigest()[:20]}"


def require_columns(table: pd.DataFrame, required: set[str], label: str) -> None:
    """Fail closed when a caller or mapping table lacks required fields."""
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValueError(f"{label} missing columns: {missing}")


def validate_event_master(table: pd.DataFrame, label: str) -> None:
    """Validate the canonical caller row grain before record-level exclusions."""
    require_columns(table, set(EVENT_REQUIRED_COLUMNS), label)
    keys = (
        table.loc[:, list(EVENT_ANALYTICAL_KEY)]
        .astype(str)
        .apply(lambda column: column.str.strip())
    )
    if keys.eq("").any(axis=None):
        raise ValueError(f"{label} has blank analytical key: {EVENT_ANALYTICAL_KEY}")
    if keys.duplicated().any():
        raise ValueError(f"{label} has duplicate analytical key: {EVENT_ANALYTICAL_KEY}")


def build_patient_uid(cohort_id: str, patient_id: str) -> str:
    """Build a cohort-namespaced patient identifier."""
    if not cohort_id.strip() or not patient_id.strip():
        raise ValueError("cohort_id and patient_id are required")
    return stable_id("FUS_PAT", cohort_id, patient_id)


def normalize_display_gene(value: object) -> str:
    """Remove only numeric parenthetical suffixes from display gene tokens."""
    if pd.isna(value):
        raise ValueError("fusion display gene must be nonblank")
    tokens = []
    for raw_token in str(value).split(","):
        token = NUMERIC_GENE_SUFFIX.sub("", raw_token.strip()).strip()
        if token:
            tokens.append(token)
    if not tokens:
        raise ValueError("fusion display gene must be nonblank")
    return ",".join(tokens)


def missing_annotation(value: object) -> bool:
    """Return whether a caller annotation value is explicitly unresolved."""
    if pd.isna(value):
        return True
    return str(value).strip().lower() in MISSING_ANNOTATION_VALUES


def intergenic_partner(row: pd.Series, partner_number: int) -> bool:
    """Identify a caller-side intergenic partner without transcript identity."""
    site = str(row.get(f"site{partner_number}", "")).strip().lower()
    return (
        site == "intergenic"
        and missing_annotation(row.get(f"gene_id{partner_number}", ""))
        and missing_annotation(row.get(f"transcript_id{partner_number}", ""))
    )


def display_gene_for_partner(row: pd.Series, partner_number: int) -> str:
    """Use an explicit intergenic sentinel or the caller partner symbol."""
    if intergenic_partner(row, partner_number):
        return "intergenic"
    field = f"gene{partner_number}"
    if field not in row:
        raise ValueError(f"fusion caller row missing {field}")
    return normalize_display_gene(row[field])


def build_patient_lineage(
    eligibility: pd.DataFrame,
    patient_mapping: pd.DataFrame | None,
    cohort_id: str,
    source_type: str,
) -> pd.DataFrame:
    """Join eligibility rows to an explicit one-to-one sample mapping."""
    require_columns(eligibility, {"sample_id"}, "eligibility manifest")
    eligible = eligibility.copy()
    eligible["sample_id"] = eligible["sample_id"].astype(str).str.strip()
    if eligible["sample_id"].eq("").any():
        raise ValueError(f"{cohort_id} eligibility has blank sample_id")
    if eligible["sample_id"].duplicated().any():
        raise ValueError(f"{cohort_id} eligibility has duplicate sample_id")
    if patient_mapping is None:
        raise ValueError(f"{cohort_id} patient mapping unresolved")
    require_columns(
        patient_mapping,
        {"sample_id", "patient_id"},
        f"{cohort_id} patient mapping",
    )
    mapping = patient_mapping.loc[:, ["sample_id", "patient_id"]].copy()
    for column in ("sample_id", "patient_id"):
        mapping[column] = mapping[column].astype(str).str.strip()
    if mapping[["sample_id", "patient_id"]].eq("").any(axis=None):
        raise ValueError(f"{cohort_id} patient mapping has blank identifiers")
    if mapping.groupby("sample_id")["patient_id"].nunique().gt(1).any():
        raise ValueError(f"{cohort_id} conflicting patient mapping")
    mapping = mapping.drop_duplicates(["sample_id", "patient_id"])
    lineage = eligible.merge(mapping, on="sample_id", how="left", validate="one_to_one")
    if lineage["patient_id"].isna().any():
        missing = lineage.loc[lineage["patient_id"].isna(), "sample_id"]
        raise ValueError(f"{cohort_id} patient mapping missing {missing.nunique()} samples")
    lineage["cohort_id"] = cohort_id
    lineage["source_type"] = source_type
    lineage["patient_uid"] = [
        build_patient_uid(cohort_id, patient_id) for patient_id in lineage["patient_id"].astype(str)
    ]
    columns = ["cohort_id", "source_type", "patient_uid", "patient_id", "sample_id"]
    extra = [column for column in lineage.columns if column not in columns]
    return lineage.loc[:, columns + extra]


def merge_patient_lineage(table: pd.DataFrame, lineage: pd.DataFrame, label: str) -> pd.DataFrame:
    """Attach patient lineage and block caller rows outside eligibility."""
    require_columns(table, {"sample_id"}, label)
    lineage_columns = [
        "sample_id",
        "patient_id",
        "patient_uid",
        "cohort_id",
        "source_type",
    ]
    merged = table.merge(
        lineage.loc[:, lineage_columns],
        on="sample_id",
        how="left",
        validate="many_to_one",
    )
    if merged["patient_uid"].isna().any():
        missing = merged.loc[merged["patient_uid"].isna(), "sample_id"]
        raise ValueError(f"{label} contains {missing.nunique()} samples outside eligibility")
    return merged


def source_config() -> pd.DataFrame:
    """Read the explicit cohort-to-caller input registry."""
    from cohort_inputs import cohort_inputs

    table = pd.DataFrame(cohort_inputs())
    required = {
        "cohort_id",
        "source_type",
        "event_master",
        "junction_master",
        "epitope_master",
        "eligibility_manifest",
        "canonicalization_audit",
    }
    missing = sorted(required - set(table.columns))
    if missing:
        raise ValueError(f"Fusion cohort source config missing columns: {missing}")
    if table["cohort_id"].duplicated().any():
        raise ValueError("Fusion cohort source config contains duplicate cohort_id")
    return table


def patient_mapping_path(cohort_id: str) -> Path:
    """Return one cohort's protected sample-to-patient mapping path."""
    return PATIENT_MAPPING_ROOT / f"{cohort_id}{PATIENT_MAPPING_SUFFIX}"


def parse_breakpoint(value: object, label: str) -> tuple[str, int]:
    """Parse one GRCh38 1-based Fusion breakpoint."""
    text = str(value or "").strip()
    match = BREAKPOINT_PATTERN.fullmatch(text)
    if not match:
        raise ValueError(f"Invalid {label}: {value}")
    contig_token = match.group(1).upper()
    if contig_token.isdigit():
        contig_number = int(contig_token)
        if not 1 <= contig_number <= 22:
            raise ValueError(f"Invalid {label} chromosome: {value}")
        chromosome = f"chr{contig_number}"
    else:
        chromosome = "chrM" if contig_token == "MT" else f"chr{contig_token}"
    coordinate = int(match.group(2))
    if coordinate <= 0:
        raise ValueError(f"Invalid {label} 1-based coordinate: {value}")
    return chromosome, coordinate


def parse_arriba_strand(value: object, label: str) -> tuple[str, str]:
    """Return explicit gene and fusion components from Arriba gene/fusion strand."""
    text = str(value or "").strip()
    parts = text.split("/")
    if len(parts) != 2:
        raise ValueError(f"Invalid {label}: {value}")

    def normalize(token: str) -> str:
        if token in {"+", "-"}:
            return token
        if token == ".":
            return "unresolved"
        raise ValueError(f"Invalid {label} component: {token!r}")

    return normalize(parts[0]), normalize(parts[1])


def readable_partner(row: pd.Series, partner_number: int) -> str:
    """Apply the reviewed intergenic and nearest-gene display semantics."""
    value = display_gene_for_partner(row, partner_number)
    return normalize_gene_symbol(value, f"gene_symbol_{partner_number}")


def formal_event_fields(row: pd.Series) -> dict[str, object]:
    """Build structured directional Fusion identity from caller fields."""
    gene_5prime = readable_partner(row, 1)
    gene_3prime = readable_partner(row, 2)
    chromosome_5prime, breakpoint_5prime = parse_breakpoint(
        row.get("breakpoint1", ""), "breakpoint1"
    )
    chromosome_3prime, breakpoint_3prime = parse_breakpoint(
        row.get("breakpoint2", ""), "breakpoint2"
    )
    gene_strand_5prime, fusion_strand_5prime = parse_arriba_strand(
        row.get("strand1(gene/fusion)", ""), "strand1(gene/fusion)"
    )
    gene_strand_3prime, fusion_strand_3prime = parse_arriba_strand(
        row.get("strand2(gene/fusion)", ""), "strand2(gene/fusion)"
    )
    event_id = format_fusion_event_id(
        gene_5prime,
        gene_3prime,
        chromosome_5prime,
        breakpoint_5prime,
        fusion_strand_5prime,
        chromosome_3prime,
        breakpoint_3prime,
        fusion_strand_3prime,
    )
    return {
        "source_id": "Fusion",
        "gene_symbol": f"{gene_5prime}-{gene_3prime}",
        "gene_symbol_5prime": gene_5prime,
        "gene_symbol_3prime": gene_3prime,
        "event_id": event_id,
        "event_key_version": "2.0.0",
        "genome_build": "GRCh38",
        "chromosome_5prime": chromosome_5prime,
        "breakpoint_5prime_1based": breakpoint_5prime,
        "strand_5prime": fusion_strand_5prime,
        "chromosome_3prime": chromosome_3prime,
        "breakpoint_3prime_1based": breakpoint_3prime,
        "strand_3prime": fusion_strand_3prime,
        "gene_strand_5prime": gene_strand_5prime,
        "gene_strand_3prime": gene_strand_3prime,
        "fusion_strand_5prime": fusion_strand_5prime,
        "fusion_strand_3prime": fusion_strand_3prime,
        "fusion_direction": "5prime_to_3prime",
    }


def load_patient_lineage(source: dict[str, str]) -> pd.DataFrame:
    """Read eligibility and attach the explicit sample-to-patient mapping."""
    cohort_id = str(source["cohort_id"])
    mapping_path = patient_mapping_path(cohort_id)
    if not mapping_path.is_file():
        raise FileNotFoundError(f"Missing protected Fusion patient mapping: {mapping_path}")
    eligibility = pd.read_csv(source["eligibility_manifest"], sep="\t", dtype=str).fillna("")
    mapping = pd.read_csv(mapping_path, sep="\t", dtype=str).fillna("")
    return build_patient_lineage(
        eligibility,
        patient_mapping=mapping,
        cohort_id=cohort_id,
        source_type=str(source["source_type"]),
    )


def attach_lineage(table: pd.DataFrame, lineage: pd.DataFrame, label: str) -> pd.DataFrame:
    """Attach the admitted patient lineage to caller records."""
    return merge_patient_lineage(table, lineage, label)


def source_record_locator(row: pd.Series) -> str:
    """Return the provider fusion_id after validating it is nonblank."""
    value = str(row.get("fusion_id", "")).strip()
    if not value:
        raise ValueError("Fusion source row has blank fusion_id")
    return value
