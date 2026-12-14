# Biological logic | Gene fusions | S2 Sequence reconstruction
# Join the selected S1 transcript pairs to the corresponding caller event and
# junction payloads within the same study.
# Verify that the source identifiers agree and that S1 completed successfully.
# A gene pair alone cannot identify the sequence to reconstruct.

"""Read and validate the declared Fusion S2 inputs.

Input grain:
- one S0 carrier row per canonical caller source record;
- one S1 row per admitted directional event and transcript-partner pair;
- one caller event row per cohort-scoped ``fusion_id``;
- one caller junction row per cohort, sample and ``fusion_id``.

Upstream admission uses the completion state plus artifact paths, sizes and TSV
row counts. Content hashes are deliberately neither calculated nor validated.
"""

from __future__ import annotations

import csv
import json
import os
import re
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
REFERENCE_ROOT_DEFAULT = Path("/opt/gcneo/data/refdata/gencode_ref_v49")
REFERENCE_ROOT_ENV = "FUSION_GENCODE_V49_DIR"
GENOME_FASTA_NAME = "GRCh38.primary_assembly.genome.fa"
GENCODE_GTF_NAME = "gencode.v49.primary_assembly.annotation.gtf"
TRANSCRIPT_FASTA_NAME = "gencode.v49.transcripts.fa"
PROTEIN_FASTA_NAME = "gencode.v49.pc_translations.fa"
# =============================================================================

SOURCE_ID = "Fusion"
NUMERIC_GENE_SUFFIX = re.compile(r"\(\d+\)$")
BREAKPOINT_PATTERN = re.compile(r"^chr([0-9]+|X|Y|M|MT):(\d+)$", re.I)
MISSING_ANNOTATION_VALUES = frozenset({"", ".", "na", "nan", "none", "null"})
COHORT_SOURCE_REQUIRED_COLUMNS = frozenset(
    {
        "cohort_id",
        "source_type",
        "event_master",
        "junction_master",
        "epitope_master",
        "eligibility_manifest",
        "canonicalization_audit",
    }
)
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
JUNCTION_REQUIRED_COLUMNS = frozenset({"sample_id", "fusion_id"})


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a TSV while requiring one unique, nonblank header."""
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
    rows: list[dict[str, str]], required: set[str] | frozenset[str], label: str
) -> None:
    """Fail clearly when a declared table lacks biological key fields."""
    observed = set(rows[0]) if rows else set()
    missing = sorted(set(required) - observed)
    if missing:
        raise ValueError(f"{label} missing columns: {missing}")


def resolve_gencode_gtf() -> Path:
    """Validate the pinned GRCh38.p14/GENCODE v49 bundle and return its GTF."""
    root = Path(os.environ.get(REFERENCE_ROOT_ENV, str(REFERENCE_ROOT_DEFAULT)))
    root = root.expanduser()
    genome_fasta = root / GENOME_FASTA_NAME
    gtf_path = root / GENCODE_GTF_NAME
    required = (
        genome_fasta,
        gtf_path,
        root / TRANSCRIPT_FASTA_NAME,
        root / PROTEIN_FASTA_NAME,
    )
    missing = [path for path in required if not path.is_file() or path.stat().st_size == 0]
    if missing:
        raise FileNotFoundError(
            "Incomplete GRCh38.p14/GENCODE v49 Fusion reference bundle: "
            + ", ".join(str(path) for path in missing)
        )
    with genome_fasta.open("r", encoding="ascii") as handle:
        first_header = handle.readline().strip()
    if not first_header.startswith(">chr"):
        raise ValueError(
            f"Fusion GRCh38 reference does not use expected chr contigs: {first_header[:80]}"
        )
    first_gtf_record = ""
    with gtf_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if line and not line.startswith("#"):
                first_gtf_record = line.rstrip("\n")
                break
    if len(first_gtf_record.split("\t")) != 9:
        raise ValueError(f"Malformed GENCODE v49 GTF: {gtf_path}")
    return gtf_path


def validate_s1_completion(
    stage_root: Path,
    project_root: Path,
    required_artifacts: dict[str, Path],
) -> dict[str, object]:
    """Admit the sealed S1 bundle without content-hash verification."""
    stage_root = Path(stage_root)
    project_root = Path(project_root).resolve()
    if (stage_root / ".running").exists() or (stage_root / ".failed").exists():
        raise RuntimeError(f"Upstream stage is incomplete or failed: {stage_root}")
    done_path = stage_root / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing upstream completion seal: {done_path}")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if payload.get("status") != "complete" or payload.get("blocking_qc_status") != "pass":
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
    if missing_columns or not manifest:
        raise ValueError(
            f"S1 output manifest is empty or missing columns {missing_columns}: {manifest_path}"
        )

    by_artifact: dict[str, dict[str, str]] = {}
    seen_keys: set[tuple[str, str, str, str]] = set()
    for row_number, row in enumerate(manifest, start=2):
        key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen_keys:
            raise ValueError(
                f"Blank or duplicate S1 output-manifest key at row {row_number}: {key}"
            )
        seen_keys.add(key)
        artifact_id = key[-1]
        if artifact_id in by_artifact:
            raise ValueError(f"Duplicate S1 artifact_id: {artifact_id}")
        by_artifact[artifact_id] = row

        declared = Path(str(row["artifact_path"]).strip())
        resolved = (
            declared.resolve() if declared.is_absolute() else (project_root / declared).resolve()
        )
        if resolved != project_root and project_root not in resolved.parents:
            raise ValueError(
                f"S1 output artifact escapes project root at row {row_number}: {declared}"
            )
        if not resolved.is_file():
            raise FileNotFoundError(
                f"S1 output artifact is missing at row {row_number}: {resolved}"
            )
        observed_size = str(resolved.stat().st_size)
        observed_rows = str(count_tsv_rows(resolved)) if resolved.suffix == ".tsv" else ""
        if str(row["file_size_bytes"]).strip() != observed_size:
            raise ValueError(f"S1 output artifact size differs from manifest: {resolved}")
        if str(row["row_count"]).strip() != observed_rows:
            raise ValueError(f"S1 output artifact row count differs from manifest: {resolved}")

    missing_artifacts = sorted(set(required_artifacts) - set(by_artifact))
    if missing_artifacts:
        raise ValueError(f"S1 output manifest lacks required artifacts: {missing_artifacts}")
    for artifact_id, expected_path in required_artifacts.items():
        declared = Path(str(by_artifact[artifact_id]["artifact_path"]).strip())
        resolved = (
            declared.resolve() if declared.is_absolute() else (project_root / declared).resolve()
        )
        if resolved != Path(expected_path).resolve():
            raise ValueError(
                "S1 required artifact path differs from the S2 input contract: "
                f"{artifact_id};declared={resolved};expected={Path(expected_path).resolve()}"
            )
    return payload


def missing_annotation(value: object) -> bool:
    return str(value or "").strip().lower() in MISSING_ANNOTATION_VALUES


def normalize_display_gene(value: object) -> str:
    """Remove only numeric parenthetical suffixes from caller gene tokens."""
    tokens = []
    for raw_token in str(value or "").split(","):
        token = NUMERIC_GENE_SUFFIX.sub("", raw_token.strip()).strip()
        if token:
            tokens.append(token)
    if not tokens:
        raise ValueError("fusion display gene must be nonblank")
    return ",".join(tokens)


def display_gene_for_partner(row: dict[str, str], partner_number: int) -> str:
    """Use the accepted explicit intergenic sentinel or caller gene label."""
    site = str(row.get(f"site{partner_number}", "")).strip().lower()
    intergenic = (
        site == "intergenic"
        and missing_annotation(row.get(f"gene_id{partner_number}", ""))
        and missing_annotation(row.get(f"transcript_id{partner_number}", ""))
    )
    if intergenic:
        return "intergenic"
    return normalize_display_gene(row.get(f"gene{partner_number}", ""))


def normalize_gene_symbol(value: object, label: str) -> str:
    gene = str(value or "").strip()
    if not gene or any(token in gene for token in ("|", ";", "\t", "\n")):
        raise ValueError(f"Invalid {label}: {value}")
    return "intergenic" if gene.lower() == "intergenic" else gene.upper()


def parse_breakpoint(value: object, label: str) -> tuple[str, int]:
    text = str(value or "").strip()
    match = BREAKPOINT_PATTERN.fullmatch(text)
    if not match:
        raise ValueError(f"Invalid {label}: {value}")
    token = match.group(1).upper()
    if token.isdigit():
        number = int(token)
        if not 1 <= number <= 22:
            raise ValueError(f"Invalid {label} chromosome: {value}")
        chromosome = f"chr{number}"
    else:
        chromosome = "chrM" if token in {"M", "MT"} else f"chr{token}"
    coordinate = int(match.group(2))
    if coordinate <= 0:
        raise ValueError(f"Invalid {label} 1-based coordinate: {value}")
    return chromosome, coordinate


def parse_arriba_strand(value: object, label: str) -> tuple[str, str]:
    parts = str(value or "").strip().split("/")
    if len(parts) != 2:
        raise ValueError(f"Invalid {label}: {value}")

    def normalize(token: str) -> str:
        if token in {"+", "-"}:
            return token
        if token == ".":
            return "unresolved"
        raise ValueError(f"Invalid {label} component: {token!r}")

    return normalize(parts[0]), normalize(parts[1])


def formal_event_fields(row: dict[str, str]) -> dict[str, object]:
    """Rebuild the protected directional exact-breakpoint event identity."""
    gene_5prime = normalize_gene_symbol(display_gene_for_partner(row, 1), "gene_symbol_5prime")
    gene_3prime = normalize_gene_symbol(display_gene_for_partner(row, 2), "gene_symbol_3prime")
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
    event_id = (
        f"{gene_5prime}-{gene_3prime} "
        f"{chromosome_5prime}:{breakpoint_5prime}({fusion_strand_5prime})-"
        f"{chromosome_3prime}:{breakpoint_3prime}({fusion_strand_3prime})"
    )
    return {
        "source_id": SOURCE_ID,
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


def load_source_payloads(
    config_rows: list[dict[str, str]],
) -> tuple[
    dict[tuple[str, str], dict[str, str]],
    dict[tuple[str, str, str], dict[str, str]],
    dict[str, Path],
]:
    """Index caller inputs inside their cohort namespace."""
    event_lookup: dict[tuple[str, str], dict[str, str]] = {}
    junction_lookup: dict[tuple[str, str, str], dict[str, str]] = {}
    inputs: dict[str, Path] = {}
    for source in config_rows:
        cohort_id = str(source["cohort_id"]).strip()
        event_path = Path(str(source["event_master"]))
        junction_path = Path(str(source["junction_master"]))
        inputs[f"{cohort_id}_event_master"] = event_path
        inputs[f"{cohort_id}_junction_master"] = junction_path
        events = read_tsv(event_path)
        junctions = read_tsv(junction_path)
        require_columns(events, EVENT_REQUIRED_COLUMNS, f"{cohort_id} event master")
        require_columns(
            junctions,
            JUNCTION_REQUIRED_COLUMNS,
            f"{cohort_id} junction master",
        )
        for row in events:
            locator = str(row.get("fusion_id", "")).strip()
            key = (cohort_id, locator)
            if not locator or key in event_lookup:
                raise ValueError(f"Blank or duplicate cohort-scoped Fusion fusion_id: {key!r}")
            event_lookup[key] = row
        for row in junctions:
            key = (
                cohort_id,
                str(row.get("sample_id", "")).strip(),
                str(row.get("fusion_id", "")).strip(),
            )
            if not all(key) or key in junction_lookup:
                raise ValueError(f"Blank or duplicate Fusion junction key: {key}")
            junction_lookup[key] = row
    return event_lookup, junction_lookup, inputs
