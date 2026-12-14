# Biological logic | Annotated splice junctions | S0 Event frequency
# Join the exact annotated carrier-gene map to recurrence and GTEx evidence.
# Export all eligible and excluded lineages with explicit membership.
# Do not infer annotation solely from a gene span or count each transcript carrying the same
# junction as a distinct patient event.

"""07: Build and atomically publish the formal Annotated_SJ S0 relation bundle."""

from __future__ import annotations

import shutil
from importlib import import_module
from pathlib import Path

import pandas as pd

_io = import_module("01_io")
_source = import_module("03_source")
_event_frequency = import_module("05_event_frequency")
_keys = import_module("06_keys")
_runtime = import_module("09_runtime")
write_tsv_atomic = _io.write_tsv_atomic
count_tsv_rows = _runtime.count_tsv_rows
manifest_rows = _runtime.manifest_rows
build_gtf_indices = _source.build_gtf_indices
gtf_intron_key = _source.gtf_intron_key
compute_recurrent_frequency = _event_frequency.recurrent_frequency
SOURCE_ID = _keys.SOURCE_ID
event_id_from_row = _keys.event_id_from_row

# Explicit output columns also apply when no annotated junction passes S0.
S0_IDENTITY_COLUMNS = (
    "source_id",
    "event_id",
    "gene_symbol",
    "neo_sj_id",
    "neo_sj_gene_lineage_id",
    "canonical_gene_id",
    "canonical_gene_name",
    "chromosome",
    "intron_start_1based",
    "intron_end_1based",
    "strand",
)
S0_MEMBERSHIP_COLUMNS = ("candidate_membership_status", "candidate_membership_reason")
S0_NORMAL_RISK_COLUMNS = (
    "hard_normal_tissue_exclusion",
    "target_organ_background_flag",
    "immune_privileged_expression_flag",
    "any_parent_tissue_not_evaluable",
)


def _strict_bool(value: object, label: str) -> bool:
    """Parse one formal boolean without treating arbitrary text as false."""
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"true", "1"}:
        return True
    if text in {"false", "0"}:
        return False
    raise ValueError(f"Invalid S0 boolean for {label}: {value!r}")


def write_input_manifest_snapshot(
    project_root: Path,
    input_paths: dict[str, Path],
    output_path: Path,
    run_id: str,
) -> int:
    """Record the complete S0 input universe before biological computation."""
    rows = manifest_rows(
        project_root,
        input_paths,
        run_id,
        SOURCE_ID,
        "S0",
    )
    write_tsv_atomic(pd.DataFrame(rows), output_path)
    return len(rows)


def validate_input_manifest_snapshots(before_path: Path, after_path: Path) -> int:
    """Compare the pre/post S0 input inventories without checksum validation."""
    required = {
        "run_id",
        "source_id",
        "stage_id",
        "artifact_id",
        "artifact_path",
        "file_size_bytes",
        "row_count",
        "sha256",
    }
    compared = required - {"sha256"}
    snapshots: list[pd.DataFrame] = []
    for path, label in ((before_path, "pre-run"), (after_path, "post-run")):
        table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        missing = sorted(required - set(table.columns))
        if missing or table.empty:
            raise ValueError(f"S0 {label} input snapshot is malformed: {missing}")
        if table["artifact_id"].duplicated().any():
            raise ValueError(f"S0 {label} input snapshot has duplicate artifact IDs")
        snapshots.append(
            table.loc[:, sorted(compared)]
            .sort_values("artifact_id", kind="stable")
            .reset_index(drop=True)
        )
    if not snapshots[0].equals(snapshots[1]):
        before = snapshots[0].set_index("artifact_id")
        after = snapshots[1].set_index("artifact_id")
        changed = sorted(
            set(before.index).symmetric_difference(after.index)
            | {
                artifact_id
                for artifact_id in set(before.index).intersection(after.index)
                if not before.loc[artifact_id].equals(after.loc[artifact_id])
            }
        )
        raise ValueError(f"S0 input artifacts changed during computation: {changed[:5]}")
    return len(snapshots[0])


def validate_manifest_artifact_metadata(
    project_root: Path,
    manifest_path: Path,
    *,
    allow_external: bool = False,
) -> int:
    """Validate artifact paths, sizes and TSV row counts without checksums."""
    root = Path(project_root).resolve()
    manifest = Path(manifest_path)
    table = pd.read_csv(manifest, sep="\t", dtype=str, keep_default_na=False)
    required = {
        "run_id",
        "source_id",
        "stage_id",
        "artifact_id",
        "artifact_path",
        "file_size_bytes",
        "row_count",
        "sha256",
    }
    missing = sorted(required - set(table.columns))
    if missing or table.empty:
        raise ValueError(f"S0 input manifest is malformed: {missing}")
    key = ["run_id", "source_id", "stage_id", "artifact_id"]
    if table.loc[:, key].apply(lambda column: column.str.strip().eq("")).any(axis=None):
        raise ValueError("S0 input manifest contains blank key fields")
    if table.duplicated(key).any():
        raise ValueError("S0 input manifest contains duplicate artifact keys")

    for row in table.itertuples(index=False):
        declared_text = str(row.artifact_path).strip()
        if not declared_text:
            raise ValueError("S0 input manifest contains a blank artifact path")
        declared = Path(declared_text)
        resolved = declared.resolve() if declared.is_absolute() else (root / declared).resolve()
        if not allow_external and resolved != root and root not in resolved.parents:
            raise ValueError(f"S0 input artifact escapes project root: {declared}")
        if not resolved.is_file() and not resolved.is_dir():
            raise FileNotFoundError(f"S0 input artifact is missing: {resolved}")
        if resolved.is_dir():
            files = [path for path in resolved.rglob("*") if path.is_file()]
            observed_size = sum(path.stat().st_size for path in files)
            observed_rows = f"directory_files={len(files)}"
        else:
            observed_size = resolved.stat().st_size
            observed_rows = str(count_tsv_rows(resolved)) if resolved.suffix == ".tsv" else ""
        if str(row.file_size_bytes).strip() != str(observed_size):
            raise ValueError(f"S0 input artifact size differs from manifest: {resolved}")
        if str(row.row_count).strip() != observed_rows:
            raise ValueError(f"S0 input artifact row count differs from manifest: {resolved}")
    return len(table)


def rewrite_staged_output_manifest_paths(
    manifest_path: Path,
    project_root: Path,
    staging_root: Path,
    final_root: Path,
) -> None:
    """Rewrite staging paths to the stable final S0 bundle paths."""
    table = pd.read_csv(manifest_path, sep="\t", dtype=str, keep_default_na=False)
    if table.empty or "artifact_path" not in table.columns:
        raise ValueError("S0 staged output manifest is empty or malformed")
    project = Path(project_root).resolve()
    staging = Path(staging_root).resolve()
    final = Path(final_root).resolve()
    staging_prefix = staging.relative_to(project).as_posix().rstrip("/") + "/"
    final_prefix = final.relative_to(project).as_posix().rstrip("/") + "/"
    paths = table["artifact_path"].astype(str)
    if not paths.str.startswith(staging_prefix).all():
        raise ValueError("S0 staged output manifest contains a path outside its bundle")
    table["artifact_path"] = paths.map(lambda value: final_prefix + value[len(staging_prefix) :])
    write_tsv_atomic(table, manifest_path)


def promote_staged_bundle(staging_root: Path, final_root: Path, run_id: str) -> None:
    """Publish a complete S0 directory without mixing old and new generations."""
    staging = Path(staging_root).resolve()
    final = Path(final_root).resolve()
    if staging.parent != final.parent or staging == final:
        raise ValueError("S0 staging and final bundles must be distinct siblings")
    if not staging.is_dir() or not (staging / ".done").is_file():
        raise ValueError("S0 staging bundle is missing its completion seal")
    rollback = final.parent / f".{final.name}.{run_id}.rollback"
    if rollback.exists():
        raise FileExistsError(f"S0 rollback path already exists: {rollback}")
    had_previous = final.exists()
    if had_previous:
        final.rename(rollback)
    try:
        staging.rename(final)
    except Exception:
        if had_previous and rollback.exists() and not final.exists():
            rollback.rename(final)
        raise
    if not (final / ".done").is_file():
        if not staging.exists():
            final.rename(staging)
        if had_previous and rollback.exists():
            rollback.rename(final)
        raise RuntimeError("Published S0 bundle lost its completion seal")
    if had_previous:
        shutil.rmtree(rollback)


def build_s0_gtf_resources(
    gtf_path: Path,
) -> tuple[
    pd.DataFrame,
    pd.DataFrame,
    set[tuple[str, str, int, int]],
]:
    """Build comprehensive annotation truth and protein-coding S0 features."""
    junctions, feature_index, junction_lineages = build_gtf_indices(
        gtf_path,
        include_junction_lineages=True,
    )
    annotation_keys = {
        (
            str(row.chromosome),
            str(row.strand),
            int(row.intron_start_1based),
            int(row.intron_end_1based),
        )
        for row in junctions.itertuples(index=False)
    }
    if not annotation_keys:
        raise ValueError("GENCODE all-biotype junction truth is empty")
    if junction_lineages.empty:
        raise ValueError("GENCODE all-biotype transcript-junction dictionary is empty")
    return feature_index, junction_lineages, annotation_keys


def build_competitor_admission_qc(
    competitor_set: pd.DataFrame,
    admission_audit: pd.DataFrame,
) -> pd.DataFrame:
    """Validate that only lineage-admitted competitors reach usage denominators."""
    required = {
        "neo_sj_gene_lineage_id",
        "neo_junction_id",
        "boundary_side",
        "competitor_junction_id",
        "competitor_gtf_annotation_status",
        "competitor_gene_relation_status",
        "competitor_admitted",
        "competitor_cohort_total_unique_reads",
        "competitor_unique_read_supported",
        "competitor_gtf_gene_count",
        "competitor_same_gene_transcript_count",
        "competitor_multi_gene_annotation",
    }
    for table, label in (
        (competitor_set, "admitted competitor set"),
        (admission_audit, "competitor admission audit"),
    ):
        missing = sorted(required - set(table.columns))
        if missing:
            raise ValueError(f"{label} missing fields: {missing}")

    key = [
        "neo_sj_gene_lineage_id",
        "boundary_side",
        "competitor_junction_id",
    ]
    if competitor_set.duplicated(key).any() or admission_audit.duplicated(key).any():
        raise ValueError("competitor admission rows must be unique by lineage and boundary")

    def as_bool(value: object) -> bool:
        if isinstance(value, bool):
            return value
        text = str(value).strip().lower()
        if text in {"true", "1"}:
            return True
        if text in {"false", "0"}:
            return False
        raise ValueError(f"invalid competitor admission boolean: {value!r}")

    admitted_mask = admission_audit["competitor_admitted"].map(as_bool)
    set_mask = competitor_set["competitor_admitted"].map(as_bool)
    admitted_keys = set(admission_audit.loc[admitted_mask, key].itertuples(index=False, name=None))
    denominator_keys = set(competitor_set[key].itertuples(index=False, name=None))
    annotated_set = competitor_set.loc[
        competitor_set["competitor_gtf_annotation_status"].eq("gtf_annotated")
    ]
    cross_gene_audit = admission_audit.loc[
        admission_audit["competitor_gene_relation_status"].eq("gtf_annotated_other_gene")
    ]
    unannotated_audit = admission_audit.loc[
        admission_audit["competitor_gtf_annotation_status"].eq("gtf_unannotated")
    ]
    multi_gene_audit = admission_audit.loc[
        admission_audit["competitor_multi_gene_annotation"].map(as_bool)
    ]
    denominator_support = pd.to_numeric(
        competitor_set["competitor_cohort_total_unique_reads"], errors="raise"
    )
    denominator_supported = competitor_set["competitor_unique_read_supported"].map(as_bool)
    zero_support_audit = admission_audit.loc[
        ~admission_audit["competitor_unique_read_supported"].map(as_bool)
    ]
    self_competitor_set = competitor_set.loc[
        competitor_set["competitor_junction_id"].eq(competitor_set["neo_junction_id"])
    ]
    self_competitor_audit = admission_audit.loc[
        admission_audit["competitor_junction_id"].eq(admission_audit["neo_junction_id"])
    ]
    checks = [
        (
            "neo_junction_is_not_its_own_competitor",
            self_competitor_set.empty and self_competitor_audit.empty,
            len(self_competitor_set) + len(self_competitor_audit),
            "physical neo junction is excluded from donor and acceptor competitor relations",
        ),
        (
            "competitor_denominator_equals_admitted_audit",
            admitted_keys == denominator_keys and bool(set_mask.all()),
            len(denominator_keys),
            "exact admitted audit key set",
        ),
        (
            "annotated_competitors_are_exact_same_gene",
            bool(
                annotated_set["competitor_gene_relation_status"].eq("gtf_exact_same_gene").all()
                and pd.to_numeric(
                    annotated_set["competitor_same_gene_transcript_count"],
                    errors="raise",
                )
                .gt(0)
                .all()
            ),
            len(annotated_set),
            "all admitted annotated rows have current-gene GTF lineage",
        ),
        (
            "cross_gene_annotated_competitors_excluded",
            bool(
                (~cross_gene_audit["competitor_admitted"].map(as_bool)).all()
                and set(cross_gene_audit[key].itertuples(index=False, name=None)).isdisjoint(
                    denominator_keys
                )
            ),
            len(cross_gene_audit),
            "all other-gene-only annotated rows remain audit-only",
        ),
        (
            "unannotated_competitors_are_explicit_span_compatible",
            bool(
                unannotated_audit["competitor_gene_relation_status"]
                .eq("gtf_unannotated_span_compatible")
                .all()
                and pd.to_numeric(
                    unannotated_audit["competitor_gtf_gene_count"],
                    errors="raise",
                )
                .eq(0)
                .all()
            ),
            len(unannotated_audit),
            "all GTF-unannotated rows retain explicit span-compatible status",
        ),
        (
            "competitor_denominator_requires_positive_unique_read_support",
            bool(denominator_supported.all() and denominator_support.gt(0).all()),
            len(zero_support_audit),
            "zero-unique-read STAR rows remain audit-only and cannot enter usage denominators",
        ),
        (
            "multi_gene_gtf_annotation_is_not_collapsed",
            bool(
                pd.to_numeric(multi_gene_audit["competitor_gtf_gene_count"], errors="raise")
                .gt(1)
                .all()
            ),
            len(multi_gene_audit),
            "multi-gene annotation remains explicit per lineage",
        ),
    ]
    return pd.DataFrame(
        [
            {
                "source_id": "Annotated_SJ",
                "stage_id": "S0",
                "check_id": check_id,
                "status": "pass" if passed else "fail",
                "observed_value": observed,
                "detail": detail,
            }
            for check_id, passed, observed, detail in checks
        ]
    )


def build_gtf_junction_dictionary(feature_index: pd.DataFrame) -> pd.DataFrame:
    """Return one versioned transcript-junction relation per adjacent exon pair."""
    required = {
        "chromosome",
        "feature",
        "start",
        "end",
        "strand",
        "gene_id",
        "gene_name",
        "transcript_id",
        "gene_type",
        "transcript_type",
    }
    missing = sorted(required - set(feature_index.columns))
    if missing:
        raise ValueError(f"GENCODE feature index missing fields: {missing}")
    exons = feature_index.loc[feature_index["feature"].eq("exon")].copy()
    if exons.empty:
        raise ValueError("GENCODE feature index contains no protein-coding exons")
    rows: list[dict[str, object]] = []
    for transcript_id, group in exons.groupby("transcript_id", sort=True):
        strands = set(group["strand"].astype(str))
        genes = set(group["gene_id"].astype(str))
        names = set(group["gene_name"].astype(str))
        if len(strands) != 1 or len(genes) != 1 or len(names) != 1:
            raise ValueError(f"Inconsistent GENCODE transcript identity: {transcript_id}")
        strand = next(iter(strands))
        ordered = group.sort_values("start", ascending=strand == "+", kind="stable")
        exon_rows = ordered.to_dict("records")
        for first, second in zip(exon_rows, exon_rows[1:], strict=False):
            chromosome, junction_strand, start, end = gtf_intron_key(first, second)
            rows.append(
                {
                    "chromosome": chromosome,
                    "strand": junction_strand,
                    "intron_start_1based": start,
                    "intron_end_1based": end,
                    "gene_id": next(iter(genes)),
                    "gene_name": next(iter(names)),
                    "transcript_id": str(transcript_id),
                }
            )
    result = pd.DataFrame(rows)
    key = [
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "gene_id",
        "transcript_id",
    ]
    if result.empty or result[key].astype(str).apply(lambda col: col.str.strip().eq("")).any(
        axis=None
    ):
        raise ValueError("GENCODE junction dictionary is empty or has blank key material")
    if result.duplicated(key).any():
        raise ValueError("GENCODE junction dictionary contains duplicate transcript junctions")
    return result.sort_values(key, kind="stable").reset_index(drop=True)


def extract_duckdb_exclusions(
    database_path: Path,
    min_tumor_reads: int,
) -> pd.DataFrame:
    """Make low-support and transcript-mapping failures explicit from the S0 DB."""
    try:
        import duckdb
    except ImportError as error:
        raise RuntimeError("DuckDB is required for formal Annotated_SJ S0") from error
    threshold = int(min_tumor_reads)
    if threshold < 1:
        raise ValueError("S0 tumor read threshold must be positive")
    connection = duckdb.connect(str(database_path), read_only=True)
    try:
        rows = connection.execute(
            f"""
            WITH annotated AS (
                SELECT *
                FROM observed_junctions
                WHERE gtf_annotation_status = 'gtf_annotated'
            ), candidate AS (
                SELECT * FROM annotated
                WHERE max_tumor_unique_reads >= {threshold}
            )
            SELECT
                junction_id AS source_record_locator,
                'event_support_gate' AS failed_step,
                'maximum_tumor_unique_reads_below_{threshold}' AS qc_reason
            FROM annotated
            WHERE max_tumor_unique_reads < {threshold}
            UNION ALL
            SELECT
                candidate.junction_id AS source_record_locator,
                'gene_aware_transcript_mapping' AS failed_step,
                'no_exact_annotated_junction_carrier_in_protein_coding_gene' AS qc_reason
            FROM candidate
            WHERE NOT EXISTS (
                SELECT 1 FROM neo_sj_gene_lineages AS lineage
                WHERE lineage.junction_id = candidate.junction_id
            )
            ORDER BY source_record_locator, failed_step, qc_reason
            """
        ).fetchdf()
    finally:
        connection.close()
    return rows


def ambiguous_strand_exclusions(
    standardized_sj_path: Path,
    *,
    memory_limit: str,
    threads: int,
    temporary_directory: Path,
) -> tuple[pd.DataFrame, int]:
    """Check source-key uniqueness and extract strand-zero rows in one parallel scan."""
    import duckdb
    import sys

    # Match Python str.strip exactly, including Unicode whitespace.
    strip_chars = "".join(chr(code) for code in range(sys.maxunicode + 1) if chr(code).isspace())
    connection = duckdb.connect()
    try:
        _event_frequency._configure_duckdb_connection(
            connection, memory_limit, threads, temporary_directory
        )
        row_count, unique_count, blank_count, ambiguous_ids = connection.execute(
            """
            WITH source AS (
                SELECT source_record_locator, star_strand_code,
                       trim(source_record_locator, ?) AS normalized_locator
                FROM read_csv(?, delim='\t', header=true, all_varchar=true)
            )
            SELECT COUNT(*), COUNT(DISTINCT normalized_locator),
                   COUNT(*) FILTER (WHERE normalized_locator IS NULL OR normalized_locator=''),
                   LIST(source_record_locator) FILTER (WHERE star_strand_code='0')
            FROM source
        """,
            [strip_chars, str(standardized_sj_path)],
        ).fetchone()
    finally:
        connection.close()
    if blank_count:
        raise ValueError("Blank formal key in standardized STAR source records")
    if unique_count != row_count:
        raise ValueError("Duplicate formal key in standardized STAR source records")
    exclusions = (
        pd.DataFrame({"source_record_locator": ambiguous_ids or []})
        .assign(
            failed_step="strand_admission",
            qc_reason="STAR_strand_code_0_not_strand_resolved",
        )
        .drop_duplicates()
        .sort_values("source_record_locator")
        .reset_index(drop=True)
    )
    return exclusions, int(row_count)


def build_formal_s0_tables(
    lineages: pd.DataFrame,
    recurrent_frequency: pd.DataFrame,
    retained_lineages: pd.DataFrame,
    *,
    cohort_id: str,
    technical_exclusions: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Build public S0 frequency/membership plus a projection-ready lineage table."""
    technical_required = {"source_record_locator", "failed_step", "qc_reason"}
    missing_technical = sorted(technical_required - set(technical_exclusions.columns))
    if missing_technical:
        raise ValueError(f"S0 technical exclusions missing fields: {missing_technical}")
    if not technical_exclusions.empty:
        technical_values = technical_exclusions.loc[:, sorted(technical_required)].astype(str)
        if technical_values.apply(lambda column: column.str.strip().eq("")).any(axis=None):
            raise ValueError("S0 technical exclusions contain blank audit fields")
    lineage_required = {
        "neo_sj_gene_lineage_id",
        "neo_sj_id",
        "junction_id",
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "canonical_gene_id",
        "canonical_gene_name",
        "competitor_status",
        "observed_sample_count",
    }
    frequency_required = {
        "neo_sj_gene_lineage_id",
        "neo_sj_id",
        "junction_id",
        "canonical_gene_id",
        "canonical_gene_name",
        "carrier_patients",
        "eligible_paired_patients",
        "positive_sample_rate",
        "recurrent",
        "observed_sample_count",
    }
    for table, required, label in (
        (lineages, lineage_required, "S0 lineages"),
        (recurrent_frequency, frequency_required, "S0 recurrence"),
    ):
        missing = sorted(required - set(table.columns))
        if missing:
            raise ValueError(f"{label} missing fields: {missing}")
    retained_required = {
        "neo_sj_gene_lineage_id",
        "retained_for_s3",
        "hard_normal_tissue_exclusion",
        "target_organ_background_flag",
        "immune_privileged_expression_flag",
        "any_parent_tissue_not_evaluable",
    }
    missing_retained = sorted(retained_required - set(retained_lineages.columns))
    if missing_retained:
        raise ValueError(f"S0 retained lineages missing fields: {missing_retained}")
    if not cohort_id.strip():
        raise ValueError("S0 cohort_id must be explicit")
    eligible = lineages.loc[lineages["competitor_status"].eq("eligible")].copy()
    joined = eligible.merge(
        recurrent_frequency,
        on=[
            "neo_sj_gene_lineage_id",
            "neo_sj_id",
            "junction_id",
            "canonical_gene_id",
            "canonical_gene_name",
            "observed_sample_count",
        ],
        how="inner",
        validate="one_to_one",
    )
    if len(joined) != len(eligible) or len(joined) != len(recurrent_frequency):
        raise ValueError("S0 eligible lineage and frequency keys are not closed")
    retained_index = {
        str(row["neo_sj_gene_lineage_id"]): row for row in retained_lineages.to_dict("records")
    }
    if len(retained_index) != len(retained_lineages):
        raise ValueError("S0 retained lineages contain duplicate lineage IDs")

    expected_recurrent_by_lineage: dict[str, bool] = {}
    for row in joined.to_dict("records"):
        lineage_id = str(row["neo_sj_gene_lineage_id"])
        n_positive = int(row["carrier_patients"])
        n_evaluable = int(row["eligible_paired_patients"])
        source_record_count = int(row["observed_sample_count"])
        if n_evaluable <= 0 or not 0 <= n_positive <= n_evaluable:
            raise ValueError(f"Invalid S0 frequency counts: {lineage_id}")
        if source_record_count < n_positive:
            raise ValueError(
                "S0 observed_sample_count cannot be smaller than qualified "
                f"carrier_patients: {lineage_id}"
            )
        expected = bool(compute_recurrent_frequency(n_positive, n_evaluable)["recurrent"])
        observed = _strict_bool(row["recurrent"], f"recurrent:{lineage_id}")
        if observed != expected:
            raise ValueError(
                f"S0 recurrence flag does not match the >=0.10 patient threshold: {lineage_id}"
            )
        expected_recurrent_by_lineage[lineage_id] = expected
    recurrent_lineage_ids = {
        lineage_id for lineage_id, recurrent in expected_recurrent_by_lineage.items() if recurrent
    }
    if set(retained_index) != recurrent_lineage_ids:
        missing = sorted(recurrent_lineage_ids - set(retained_index))[:5]
        unexpected = sorted(set(retained_index) - recurrent_lineage_ids)[:5]
        raise ValueError(
            "S0 recurrent lineage and GTEx event-risk keys are not closed: "
            f"missing={missing};unexpected={unexpected}"
        )

    frequency_rows: list[dict[str, object]] = []
    membership_rows: list[dict[str, object]] = []
    projection_rows: list[dict[str, object]] = []
    event_to_lineage: dict[str, str] = {}
    for row in joined.to_dict("records"):
        event_id = event_id_from_row(row)
        lineage_id = str(row["neo_sj_gene_lineage_id"])
        prior = event_to_lineage.setdefault(event_id, lineage_id)
        if prior != lineage_id:
            raise ValueError(f"S0 readable event ID collision: {event_id}")
        n_positive = int(row["carrier_patients"])
        n_evaluable = int(row["eligible_paired_patients"])
        frequency = float(row["positive_sample_rate"])
        if abs(frequency - n_positive / n_evaluable) > 1e-12:
            raise ValueError(f"S0 frequency does not equal numerator/denominator: {lineage_id}")
        risk = retained_index.get(lineage_id, {})
        recurrent = expected_recurrent_by_lineage[lineage_id]
        if recurrent:
            retained = _strict_bool(risk["retained_for_s3"], f"retained_for_s3:{lineage_id}")
            hard_exclusion = _strict_bool(
                risk["hard_normal_tissue_exclusion"],
                f"hard_normal_tissue_exclusion:{lineage_id}",
            )
            if retained != (not hard_exclusion):
                raise ValueError(
                    "S0 retained_for_s3 must equal recurrent AND NOT GTEx hard exclusion: "
                    f"{lineage_id}"
                )
            for flag in (
                "target_organ_background_flag",
                "immune_privileged_expression_flag",
                "any_parent_tissue_not_evaluable",
            ):
                _strict_bool(risk[flag], f"{flag}:{lineage_id}")
        else:
            retained = False
            hard_exclusion = False
        if retained:
            membership_status = "included"
            membership_reason = "patient_recurrent_and_passed_GTEx_normal_tissue_policy"
        elif not recurrent:
            membership_status = "excluded"
            membership_reason = "patient_frequency_below_0.10"
        else:
            if not hard_exclusion:
                raise ValueError(
                    f"Recurrent excluded lineage lacks a GTEx hard exclusion: {lineage_id}"
                )
            membership_status = "excluded"
            membership_reason = "GTEx_hard_normal_tissue_exclusion"
        identity = {
            "source_id": SOURCE_ID,
            "event_id": event_id,
            "gene_symbol": row["canonical_gene_name"],
            "neo_sj_id": row["neo_sj_id"],
            "neo_sj_gene_lineage_id": lineage_id,
            "canonical_gene_id": row["canonical_gene_id"],
            "canonical_gene_name": row["canonical_gene_name"],
            "chromosome": row["chromosome"],
            "intron_start_1based": row["intron_start_1based"],
            "intron_end_1based": row["intron_end_1based"],
            "strand": row["strand"],
        }
        frequency_rows.append(
            {
                **identity,
                "cohort_id": cohort_id,
                "n_positive": n_positive,
                "n_evaluable": n_evaluable,
                "frequency": frequency,
                "frequency_level": "event",
                "aggregation_level": "cohort",
                "deduplication_unit": "patient",
                "denominator_definition": "unique_patient_with_exactly_one_registered_tumor_normal_pair",
            }
        )
        membership_rows.append(
            {
                **identity,
                "candidate_membership_status": membership_status,
                "candidate_membership_reason": membership_reason,
            }
        )
        projection_rows.append(
            {
                **row,
                **identity,
                "retained_for_s3": retained,
                "candidate_membership_status": membership_status,
                "candidate_membership_reason": membership_reason,
                **{
                    field: risk.get(field, "")
                    for field in (
                        "hard_normal_tissue_exclusion",
                        "target_organ_background_flag",
                        "immune_privileged_expression_flag",
                        "any_parent_tissue_not_evaluable",
                    )
                },
            }
        )

    frequency_table = pd.DataFrame(
        frequency_rows,
        columns=[
            *S0_IDENTITY_COLUMNS,
            "cohort_id",
            "n_positive",
            "n_evaluable",
            "frequency",
            "frequency_level",
            "aggregation_level",
            "deduplication_unit",
            "denominator_definition",
        ],
    )
    membership_table = pd.DataFrame(
        membership_rows, columns=[*S0_IDENTITY_COLUMNS, *S0_MEMBERSHIP_COLUMNS]
    )
    projection_table = pd.DataFrame(
        projection_rows,
        columns=list(
            dict.fromkeys(
                [
                    *joined.columns,
                    *S0_IDENTITY_COLUMNS,
                    "retained_for_s3",
                    *S0_MEMBERSHIP_COLUMNS,
                    *S0_NORMAL_RISK_COLUMNS,
                ]
            )
        ),
    )
    if frequency_table.duplicated(["source_id", "event_id", "cohort_id"]).any():
        raise ValueError("S0 frequency primary key is not unique")
    if membership_table.duplicated(["source_id", "event_id"]).any():
        raise ValueError("S0 membership primary key is not unique")

    exclusion_parts = [technical_exclusions.copy()]
    ineligible = lineages.loc[lineages["competitor_status"].ne("eligible")]
    exclusion_parts.append(
        pd.DataFrame(
            [
                {
                    "source_record_locator": row["neo_sj_gene_lineage_id"],
                    "failed_step": "dual_boundary_competitor_admission",
                    "qc_reason": (
                        "no_unique_read_supported_GTF_annotated_same_gene_boundary_competitor"
                    ),
                }
                for row in ineligible.to_dict("records")
            ]
        )
    )
    exclusions = pd.concat(exclusion_parts, ignore_index=True)
    if exclusions.empty:
        exclusions = pd.DataFrame(
            columns=["source_id", "source_record_locator", "failed_step", "qc_reason"]
        )
    else:
        exclusions.insert(0, "source_id", SOURCE_ID)
        exclusions = (
            exclusions.drop_duplicates(
                ["source_id", "source_record_locator", "failed_step", "qc_reason"]
            )
            .sort_values(["source_record_locator", "failed_step", "qc_reason"], kind="stable")
            .reset_index(drop=True)
        )

    qc = pd.DataFrame(
        [
            {
                "source_id": SOURCE_ID,
                "stage_id": "S0",
                "check_id": "frequency_exact_from_patient_counts",
                "status": "pass",
                "observed_value": len(frequency_table),
                "detail": "every frequency equals n_positive divided by n_evaluable",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S0",
                "check_id": "event_membership_partition_complete",
                "status": "pass",
                "observed_value": len(membership_table),
                "detail": "every eligible gene-aware lineage has exactly one membership state",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S0",
                "check_id": "technical_exclusions_explicit",
                "status": "pass",
                "observed_value": len(exclusions),
                "detail": "low support strand mapping and competitor failures are retained",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S0",
                "check_id": "recurrent_gtex_membership_relation_closed",
                "status": "pass",
                "observed_value": len(recurrent_lineage_ids),
                "detail": "every recurrent lineage has one GTEx event-risk row and retained equals not hard exclusion",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S0",
                "check_id": "readable_event_id_collision_free",
                "status": "pass",
                "observed_value": len(event_to_lineage),
                "detail": "each readable event ID resolves to exactly one versioned gene-aware lineage",
            },
        ]
    )
    return {
        "event_frequency_master": frequency_table,
        "event_membership": membership_table,
        "exclusion_audit": exclusions,
        "qc": qc,
        "retained_lineage_master": projection_table,
    }


__all__ = (
    "ambiguous_strand_exclusions",
    "build_competitor_admission_qc",
    "build_formal_s0_tables",
    "build_gtf_junction_dictionary",
    "build_s0_gtf_resources",
    "extract_duckdb_exclusions",
    "promote_staged_bundle",
    "rewrite_staged_output_manifest_paths",
    "validate_input_manifest_snapshots",
    "validate_manifest_artifact_metadata",
    "write_input_manifest_snapshot",
)
