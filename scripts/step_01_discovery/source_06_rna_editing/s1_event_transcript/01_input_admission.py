# Biological logic | RNA editing | S1 Event and transcript interpretation
# Count distinct patients carrying each retained forward allele and strand over all
# registered pairs.
# Test recurrence ≥10% by integer comparison.
# Report both editing classes but pass only shared A-to-I sites linked to same-strand coding
# genes into transcript projection.

"""Admit the sealed Editing S0 tables and source-specific S1 configuration."""

from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
UPSTREAM_STAGE_ID = "S0"
MANIFEST_FIELDS = (
    "run_id",
    "source_id",
    "stage_id",
    "artifact_id",
    "artifact_path",
    "file_size_bytes",
    "row_count",
    "sha256",
)
SHARED_MIN_FREQUENCY = Fraction("0.10")
KEY = ["chromosome", "position_1based", "genomic_ref", "genomic_alt", "strand"]
SAMPLE = ["patient_id", "tumor_sample_id"]
PAIR = [*SAMPLE, "adjacent_sample_id"]
CALLS = [*PAIR, *KEY, "editing_class", "source_row_T", "coding_annotation_id", "passed_final"]
PAIR_COUNTS = ["n_tpos_nneg", "n_passed_final"]
GENES = ["coding_annotation_id", "gene_id", "gene_symbol", "gene_strand", "overlaps_exon"]
# =============================================================================


def mainline_root(project_root: Path) -> Path:
    return Path(project_root) / "02_publication_mainline" / "04_editing"


def read_tsv_with_fields(path: Path) -> tuple[list[dict[str, str]], tuple[str, ...]]:
    """Read one UTF-8 TSV and reject malformed headers or row widths."""
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty TSV: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = tuple(reader.fieldnames or ())
        if not fields or any(not field for field in fields):
            raise ValueError(f"TSV lacks a valid header: {path}")
        if len(fields) != len(set(fields)):
            raise ValueError(f"TSV has duplicate header fields: {path}")
        rows = []
        for row_number, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"TSV row width differs from its header: {path}:{row_number}")
            rows.append(row)
    return rows, fields


def read_tsv(path: Path) -> list[dict[str, str]]:
    return read_tsv_with_fields(path)[0]


def count_tsv_rows(path: Path) -> int:
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        if not handle.readline():
            raise ValueError(f"Empty TSV: {path}")
        return sum(1 for _ in handle)


def _resolve_manifest_path(project_root: Path, declared: str) -> Path:
    path = Path(str(declared).strip())
    if not str(path):
        raise ValueError("Blank artifact path in Editing S0 manifest")
    return path.resolve() if path.is_absolute() else (Path(project_root) / path).resolve()


def _validate_s0_manifest(
    manifest_path: Path,
    project_root: Path,
    expected_run_id: str,
    required_artifacts: dict[str, Path],
) -> int:
    rows, fields = read_tsv_with_fields(manifest_path)
    missing = sorted(set(MANIFEST_FIELDS) - set(fields))
    if missing or not rows:
        raise ValueError(f"Malformed Editing S0 output manifest: missing={missing}")
    project_root = Path(project_root).resolve()
    seen: set[tuple[str, str, str, str]] = set()
    by_artifact: dict[str, dict[str, str]] = {}
    for row_number, row in enumerate(rows, start=2):
        key = tuple(
            str(row[field]).strip() for field in ("run_id", "source_id", "stage_id", "artifact_id")
        )
        if any(not value for value in key) or key in seen:
            raise ValueError(
                f"Blank or duplicate Editing S0 manifest key at row {row_number}: {key}"
            )
        seen.add(key)
        if key[0] != expected_run_id or key[1:] != (
            SOURCE_ID,
            UPSTREAM_STAGE_ID,
            key[3],
        ):
            raise ValueError(f"Editing S0 manifest identity mismatch at row {row_number}: {key}")
        if key[3] in by_artifact:
            raise ValueError(f"Duplicate Editing S0 artifact ID: {key[3]}")
        by_artifact[key[3]] = row
        resolved = _resolve_manifest_path(project_root, row["artifact_path"])
        if resolved != project_root and project_root not in resolved.parents:
            raise ValueError(f"Editing S0 output escapes project root: {resolved}")
        if not resolved.is_file():
            raise FileNotFoundError(f"Editing S0 output is missing: {resolved}")
        observed_size = resolved.stat().st_size
        observed_rows = count_tsv_rows(resolved) if resolved.suffix == ".tsv" else ""
        if str(row["file_size_bytes"]).strip() != str(observed_size):
            raise ValueError(f"Editing S0 output size differs from manifest: {resolved}")
        if str(row["row_count"]).strip() != str(observed_rows):
            raise ValueError(f"Editing S0 output row count differs from manifest: {resolved}")
    missing_artifacts = sorted(set(required_artifacts) - set(by_artifact))
    if missing_artifacts:
        raise ValueError(f"Editing S0 manifest lacks required S1 inputs: {missing_artifacts}")
    for artifact_id, expected in required_artifacts.items():
        observed = _resolve_manifest_path(project_root, by_artifact[artifact_id]["artifact_path"])
        if observed != Path(expected).resolve():
            raise ValueError(
                "Editing S0 artifact path differs from S1 contract: "
                f"{artifact_id};observed={observed};expected={Path(expected).resolve()}"
            )
    return len(rows)


def validate_s0_completion(
    stage_root: Path,
    project_root: Path,
    required_artifacts: dict[str, Path],
) -> dict[str, object]:
    """Admit S0 by state, artifact identity, path, size and row count only."""
    stage_root = Path(stage_root)
    if (stage_root / ".running").exists() or (stage_root / ".failed").exists():
        raise RuntimeError(f"Editing S0 is incomplete or failed: {stage_root}")
    done_path = stage_root / ".done"
    if not done_path.is_file():
        raise FileNotFoundError(f"Missing Editing S0 completion marker: {done_path}")
    payload = json.loads(done_path.read_text(encoding="utf-8"))
    if (
        payload.get("status") != "complete"
        or payload.get("blocking_qc_status") != "pass"
        or payload.get("stage_id") != UPSTREAM_STAGE_ID
        or not str(payload.get("run_id", "")).strip()
    ):
        raise ValueError(f"Invalid Editing S0 completion marker: {done_path}")
    _validate_s0_manifest(
        stage_root / "logs" / "05_output_manifest.tsv",
        project_root,
        str(payload["run_id"]).strip(),
        required_artifacts,
    )
    return payload


def _unique_index(
    rows: list[dict[str, str]], key_field: str, label: str
) -> dict[str, dict[str, str]]:
    output: dict[str, dict[str, str]] = {}
    for row_number, row in enumerate(rows, start=2):
        key = str(row.get(key_field, "")).strip()
        if not key or key in output:
            raise ValueError(f"Blank or duplicate {label} at row {row_number}: {key!r}")
        output[key] = row
    return output


def prepare_s0_inputs(
    frequency: list[dict[str, str]],
    membership: list[dict[str, str]],
    carriers: list[dict[str, str]],
    source_rows: list[dict[str, str]],
    *,
    allow_empty: bool = False,
) -> dict[str, object]:
    """Validate S0 relations and expose the unchanged S1 site/carrier inputs."""
    frequency_by_site = _unique_index(frequency, "editing_site_id", "S0 frequency editing_site_id")
    membership_by_site = _unique_index(
        membership, "editing_site_id", "S0 membership editing_site_id"
    )
    source_by_locator = _unique_index(
        source_rows, "source_record_locator", "S0 source_record_locator"
    )
    included_sites = {
        site_id
        for site_id, row in membership_by_site.items()
        if row.get("frequency_gate_status") == "included"
    }
    if not included_sites and not allow_empty:
        raise ValueError("Editing S1 has no frequency-admitted sites")
    if not included_sites <= set(frequency_by_site):
        raise ValueError(
            "Editing S1 membership contains sites absent from S0 frequency: "
            f"{sorted(included_sites - set(frequency_by_site))[:5]}"
        )

    representative: dict[str, dict[str, str]] = {}
    samples_by_site: dict[str, set[str]] = defaultdict(set)
    patients_by_site: dict[str, set[str]] = defaultdict(set)
    carrier_keys: set[tuple[str, str, str]] = set()
    identity_by_site: dict[str, tuple[str, str, str, str, str]] = {}
    for row_number, carrier in enumerate(carriers, start=2):
        site_id = str(carrier.get("editing_site_id", "")).strip()
        if site_id not in included_sites:
            continue
        locator = str(carrier.get("source_record_locator", "")).strip()
        patient_id = str(carrier.get("patient_id", "")).strip()
        rna_sample_id = str(carrier.get("rna_sample_id", "")).strip()
        key = (site_id, patient_id, locator)
        if any(not value for value in key) or key in carrier_keys:
            raise ValueError(f"Blank or duplicate S0 carrier relation at row {row_number}: {key}")
        carrier_keys.add(key)
        if locator not in source_by_locator:
            raise ValueError(f"S0 carrier lacks source lineage: {locator}")
        source = source_by_locator[locator]
        if (
            str(source.get("editing_site_id", "")).strip() != site_id
            or str(source.get("rna_sample_id", "")).strip() != rna_sample_id
        ):
            raise ValueError(
                f"S0 carrier/source lineage mismatch: site={site_id};locator={locator}"
            )
        gene = str(source.get("Gene.gencodeV49") or source.get("gene_symbol", "")).strip()
        identity = (
            gene,
            str(source["genome_build"]),
            str(source["gene_id"]),
            str(source["strand"]),
            str(source["annotation_version"]),
            str(source.get("chromosome", "")).strip(),
            str(source.get("position_1based", "")).strip(),
            str(source.get("ref", "")).strip().upper(),
            str(source.get("alt", "")).strip().upper(),
        )
        if any(not value for value in identity):
            raise ValueError(f"Incomplete S0 site identity for {site_id}: {identity}")
        previous = identity_by_site.setdefault(site_id, identity)
        if previous != identity:
            raise ValueError(
                f"Conflicting S0 source identity for {site_id}: {previous} != {identity}"
            )
        representative.setdefault(site_id, source)
        samples_by_site[site_id].add(rna_sample_id)
        patients_by_site[site_id].add(patient_id)

    if set(representative) != included_sites or set(samples_by_site) != included_sites:
        raise ValueError(
            "Editing S1 S0 lineage closure failed: "
            f"missing={sorted(included_sites - set(representative))[:5]}"
        )
    for site_id in sorted(included_sites):
        row = frequency_by_site[site_id]
        if row.get("frequency_gate_status") != "included":
            raise ValueError(f"S0 frequency/membership gate mismatch: {site_id}")
        n_positive = int(row["n_positive"])
        n_evaluable = int(row["n_evaluable"])
        observed_frequency = float(row["frequency"])
        if n_positive != len(patients_by_site[site_id]) or n_evaluable <= 0:
            raise ValueError(
                f"S0 carrier/frequency count mismatch for {site_id}: "
                f"declared={n_positive};observed={len(patients_by_site[site_id])}"
            )
        if not math.isclose(
            observed_frequency, n_positive / n_evaluable, rel_tol=0.0, abs_tol=1e-12
        ):
            raise ValueError(f"S0 frequency arithmetic mismatch for {site_id}")
    return {
        "included_sites": included_sites,
        "frequency_by_site": frequency_by_site,
        "representative": representative,
        "samples_by_site": samples_by_site,
    }


def prepare_paired_s0(s0_dir: Path, manifest_path: Path, cohort_id: str, format_site_id):
    """Return physical frequencies, the four native S1 relations, and TPM paths."""
    import pandas as pd

    manifest = pd.read_csv(manifest_path, sep="\t", dtype="string")
    roster = manifest[PAIR]
    if (
        roster.empty
        or roster.isna().any().any()
        or roster.eq("").any().any()
        or not roster.patient_id.is_unique
        or not pd.concat([roster.tumor_sample_id, roster.adjacent_sample_id]).is_unique
    ):
        raise ValueError(
            "Paired manifest requires unique patient IDs and unique RNA sample IDs across tissues"
        )
    expression_paths = {
        sample: (manifest_path.parent / value).resolve()
        for sample, value in zip(
            manifest.tumor_sample_id,
            manifest.tumor_tpm_path.fillna("")
            if "tumor_tpm_path" in manifest
            else [""] * len(manifest),
        )
        if value
    }

    qc = pd.read_csv(
        s0_dir / "sample_pair_qc.tsv",
        sep="\t",
        usecols=PAIR + PAIR_COUNTS,
        dtype={**dict.fromkeys(PAIR, "string"), **dict.fromkeys(PAIR_COUNTS, "Int64")},
    )
    if (
        qc.isna().any().any()
        or qc[PAIR_COUNTS].lt(0).any().any()
        or qc.n_passed_final.gt(qc.n_tpos_nneg).any()
        or not qc.patient_id.is_unique
    ):
        raise ValueError("S0 sample-pair QC requires one complete, valid count record per patient")
    expected = roster.set_index("patient_id").sort_index()
    completed = qc.set_index("patient_id").sort_index()
    if not completed[PAIR[1:]].equals(expected):
        raise ValueError("S0 completed RNA pairs do not exactly match the S1 manifest")

    calls = pd.read_csv(
        s0_dir / "patient_sites.tsv.gz",
        sep="\t",
        usecols=CALLS,
        dtype={
            **dict.fromkeys(PAIR, "string"),
            "position_1based": "Int64",
            "source_row_T": "Int64",
            "coding_annotation_id": "Int64",
            "passed_final": "string",
        },
    )
    if calls[CALLS].isna().any().any() or calls.duplicated(["patient_id", *KEY]).any():
        raise ValueError("S0 rows must have complete identities and unique patient–site keys")
    for field in PAIR[1:]:
        known_sample = calls.patient_id.map(expected[field])
        if known_sample.isna().any() or not known_sample.eq(calls[field]).all():
            raise ValueError(f"S0 site rows do not match the registered {field}")
    if calls.position_1based.le(0).any() or calls.source_row_T.le(0).any():
        raise ValueError("S0 positions and tumor RNA source rows must be positive")
    classes = (calls.genomic_ref + calls.genomic_alt + calls.strand).map(
        {
            "AG+": "A-to-I",
            "TC-": "A-to-I",
            "CT+": "C-to-U",
            "GA-": "C-to-U",
        }
    )
    if not classes.eq(calls.editing_class).all():
        raise ValueError("S0 editing classes must agree with the forward allele and strand")
    passed = calls.passed_final.str.lower()
    if not passed.isin(["true", "false", "0", "1"]).all():
        raise ValueError("S0 passed_final must be boolean")
    retained = calls.loc[passed.isin(["true", "1"])]
    for field, rows in zip(PAIR_COUNTS, (calls, retained)):
        observed = rows.groupby("patient_id").size().reindex(completed.index, fill_value=0)
        if not completed[field].eq(observed).all():
            raise ValueError(f"S0 site rows do not reproduce completed per-patient {field} counts")

    denominator = len(roster)
    recurrence = (
        retained.groupby([*KEY, "editing_class"], sort=True)
        .size()
        .rename("n_positive")
        .reset_index()
    )
    recurrence["n_evaluable"] = denominator
    recurrence["frequency"] = recurrence.n_positive / denominator
    recurrence["is_shared"] = (
        SHARED_MIN_FREQUENCY.denominator * recurrence.n_positive
        >= SHARED_MIN_FREQUENCY.numerator * denominator
    )
    recurrence["cohort_id"] = cohort_id
    peptides = recurrence.loc[recurrence.is_shared & recurrence.editing_class.eq("A-to-I")]
    if peptides.empty:
        return recurrence, ([], [], [], []), expression_paths

    gene_map = pd.read_csv(
        s0_dir / "coding_annotation_genes.tsv",
        sep="\t",
        usecols=GENES,
        dtype={"coding_annotation_id": "Int64", "overlaps_exon": "boolean"},
    )
    if (
        gene_map[GENES].isna().any().any()
        or gene_map.duplicated(["coding_annotation_id", "gene_id"]).any()
    ):
        raise ValueError("S0 coding annotation must identify each gene once per annotation")
    matched = retained.merge(peptides.drop(columns="editing_class"), on=KEY, validate="many_to_one")
    expanded = matched.merge(
        gene_map, on="coding_annotation_id", how="left", validate="many_to_many"
    )
    if expanded.gene_id.isna().any() or not expanded.strand.eq(expanded.gene_strand).all():
        raise ValueError("Shared A-to-I calls lack a same-strand protein-coding gene")
    if expanded.duplicated(["patient_id", *KEY, "gene_id"]).any():
        raise ValueError("S0 coding annotation duplicated a patient–site–gene relation")

    # A transcript CDS can only contain exonic bases for that gene. Keep the
    # physical recurrence above, but never allocate native IDs to intronic rows.
    expanded = expanded.loc[expanded.overlaps_exon].drop(columns="overlaps_exon")
    if expanded.empty:
        return recurrence, ([], [], [], []), expression_paths

    source = expanded.assign(
        source_id="Editing",
        genome_build="GRCh38",
        annotation_version="GENCODE_v49",
        rna_sample_id=expanded.tumor_sample_id,
        ref=expanded.genomic_ref,
        alt=expanded.genomic_alt,
        transcript_ref="A",
        transcript_alt="G",
        frequency_level="patient",
        deduplication_unit="patient_union_with_explicit_source_lineage",
        denominator_definition="registered_paired_RNA_patients",
        frequency_tier="common_primary",
        frequency_gate_status="included",
        frequency_gate_reason=f"patient_frequency_ge_{float(SHARED_MIN_FREQUENCY):.2f}",
        carrier_status="retained_by_paired_S0",
        source_record_locator=(
            expanded.tumor_sample_id
            + ":"
            + expanded.source_row_T.astype(str)
            + "|"
            + expanded.gene_id
        ),
    )
    source["academic_id"] = (
        source.gene_symbol
        + " "
        + source.chromosome
        + ":"
        + source.position_1based.astype(str)
        + " "
        + source.genomic_ref
        + ">"
        + source.genomic_alt
        + " ("
        + source.strand
        + ")"
    )
    rows = source.to_dict("records")
    for row in rows:
        row["editing_site_id"] = row["event_id"] = format_site_id(row)
    source = pd.DataFrame(rows)
    if source.duplicated(["editing_site_id", "patient_id"]).any():
        raise ValueError("Multiple exonic gene records mapped to the same native S1 site ID")
    frequency = source.drop_duplicates("editing_site_id").drop(
        columns=[
            *PAIR,
            "source_row_T",
            "coding_annotation_id",
            "passed_final",
            "gene_strand",
            "rna_sample_id",
            "carrier_status",
            "source_record_locator",
        ]
    )
    membership = frequency[
        ["source_id", "editing_site_id", "frequency_gate_status", "frequency_gate_reason"]
    ]
    carriers = source[
        [
            "source_id",
            "editing_site_id",
            "patient_id",
            "rna_sample_id",
            "source_record_locator",
            "carrier_status",
        ]
    ]
    return (
        recurrence,
        (
            frequency.to_dict("records"),
            membership.to_dict("records"),
            carriers.to_dict("records"),
            rows,
        ),
        expression_paths,
    )
