# Biological logic | Annotated splice junctions | S0 Event frequency
# Verify that reused STAR observations describe the same samples and inputs as the requested
# annotated-junction subset.
# Filter the sample-level observations before rebuilding counts.
# Gene-specific recurrence must use the requested paired population, not the size of
# the cached cohort.

"""Reuse sample-level source observations for an explicitly smaller paired cohort."""

from __future__ import annotations

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import csv
import json
import os
import shutil

import duckdb
import pandas as pd
import polars as pl

# =============================================================================
# Parameters
# =============================================================================
CSV_BATCH_ROWS = 250_000
CACHE_MEMORY_LIMIT = "4GB"
PAIR_IDENTITY_FIELDS = [
    "study",
    "patient_id",
    "sample_id",
    "sample_role",
    "sj_path",
    "rsem_gene_path",
]
REFERENCE_BASE_FIELDS = [
    "transcript_id",
    "gene_id",
    "gene_name",
    "chromosome",
    "strand",
    "start",
    "end",
    "gene_type",
    "transcript_type",
]
REFERENCE_COORDINATES = ["chromosome", "strand", "intron_start_1based", "intron_end_1based"]


def file_info(path):
    path = Path(path).resolve()
    stat = path.stat()
    return {"path": str(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def validate_sample_subset(old_pairs, paired):
    """Require unchanged source paths, roles and patient identity for every kept sample."""
    assert old_pairs.sample_id.is_unique and paired.sample_id.is_unique
    missing = set(paired.sample_id) - set(old_pairs.sample_id)
    if missing:
        raise ValueError(f"Source-count cache lacks registered samples: {sorted(missing)[:5]}")
    old = old_pairs.set_index("sample_id").loc[paired.sample_id]
    new = paired.set_index("sample_id")
    for field in [name for name in PAIR_IDENTITY_FIELDS if name != "sample_id"]:
        if old[field].fillna("").astype(str).tolist() != new[field].fillna("").astype(str).tolist():
            raise ValueError(f"Source-count cache sample identity changed: {field}")


def prepare_source_cache(cache_root, stage_root, work_root, paired, *, database_name, threads=1):
    """Preserve one completed source-count checkpoint, never old carrier or usage calls."""
    cache_root, stage_root, work_root = map(Path, (cache_root, stage_root, work_root))
    manifest_path = cache_root / "source_cache.json"
    if manifest_path.is_file():
        metadata = json.loads(manifest_path.read_text(encoding="utf-8"))
        if metadata["status"] != "complete":
            raise ValueError("Source-count cache is incomplete")
        for key, info in metadata["artifacts"].items():
            if file_info(info["path"]) != info:
                raise ValueError(f"Source-count cache artifact changed: {key}")
    else:
        if any((stage_root / name).exists() for name in (".running", ".failed")):
            raise ValueError("Source-count cache requires a completed prior S0")
        done = json.loads((stage_root / ".done").read_text(encoding="utf-8"))
        if done["status"] != "complete" or done["blocking_qc_status"] != "pass":
            raise ValueError("Prior S0 did not pass")
        checkpoints = {
            phase: json.loads(
                (work_root / "checkpoints" / f"{phase}.json").read_text(encoding="utf-8")
            )
            for phase in ("star_standardization", "tumor_reference_expression", "star_final_qc")
        }
        for phase, payload in checkpoints.items():
            for key, info in payload["outputs"].items():
                if file_info(info["path"]) != info:
                    raise ValueError(f"Prior source artifact changed: {phase}:{key}")
        old_pairs = pd.read_csv(
            stage_root / "08_paired_sample_manifest.tsv", sep="\t", dtype=str, keep_default_na=False
        )
        validate_sample_subset(old_pairs, paired)
        if len(paired) >= len(old_pairs):
            raise ValueError("New source-count checkpoint requires a strict sample subset")
        cache_root.mkdir(parents=True, exist_ok=True)
        star = Path(checkpoints["star_standardization"]["outputs"]["star_sj_standardized"]["path"])
        cached_star = cache_root / "standardized_star.tsv"
        if cached_star.exists():
            if not os.path.samefile(star, cached_star):
                raise ValueError("Existing source STAR checkpoint is not the same original file")
        else:
            # The subsequent formal write uses atomic replacement, leaving this inode intact.
            os.link(star, cached_star)
        old_pairs.to_csv(cache_root / "paired_samples.tsv", sep="\t", index=False)
        artifacts = {
            "standardized_star": cached_star,
            "paired_samples": cache_root / "paired_samples.tsv",
        }
        for key in ("tumor_isoform_manifest", "transcript_study_medians"):
            source = Path(checkpoints["tumor_reference_expression"]["outputs"][key]["path"])
            destination = cache_root / source.name
            shutil.copy2(source, destination)
            artifacts[key] = destination
        source = Path(checkpoints["star_final_qc"]["outputs"]["strand_exclusions"]["path"])
        shutil.copy2(source, cache_root / "strand_exclusions.tsv")
        artifacts["strand_exclusions"] = cache_root / "strand_exclusions.tsv"
        database = work_root / database_name
        completed_ns = int(datetime.fromisoformat(done["completed_at_utc"]).timestamp() * 1e9)
        if database.stat().st_mtime_ns > completed_ns:
            raise ValueError("Prior sample-count database changed after S0 completion")
        with duckdb.connect(
            str(database),
            read_only=True,
            config={"threads": threads, "memory_limit": CACHE_MEMORY_LIMIT},
        ) as connection:
            counts = {}
            for table, key in (
                ("sample_relevant_counts", "sample_counts"),
                ("relevant_junctions", "relevant_junctions"),
            ):
                destination = cache_root / f"{key}.parquet"
                temporary = destination.with_suffix(".partial.parquet")
                connection.execute(
                    f"COPY (SELECT * FROM {table}) TO ? (FORMAT PARQUET, COMPRESSION ZSTD)",
                    [str(temporary)],
                )
                temporary.replace(destination)
                artifacts[key] = destination
                counts[key] = connection.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
        metadata = {
            "status": "complete",
            "created_at_utc": datetime.now(timezone.utc).isoformat(),
            "source_stage_root": str(stage_root.resolve()),
            "source_run_id": done["run_id"],
            "source_done": done,
            "source_checkpoints": checkpoints,
            "source_database": file_info(database),
            "n_source_samples": len(old_pairs),
            "counts": counts,
            "artifacts": {key: file_info(path) for key, path in artifacts.items()},
            "scope": "raw per-sample SJ counts, source-row provenance, and unchanged per-study expression medians; no carrier or usage reuse",
        }
        manifest_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    old_pairs = pd.read_csv(
        metadata["artifacts"]["paired_samples"]["path"], sep="\t", dtype=str, keep_default_na=False
    )
    validate_sample_subset(old_pairs, paired)
    for phase in ("star_standardization", "tumor_reference_expression"):
        previous = metadata["source_checkpoints"][phase]["inputs"]
        for sample in paired.itertuples(index=False):
            key = (
                f"star_sj_{sample.sample_id}"
                if phase == "star_standardization"
                else f"rsem_isoform_{sample.sample_id}"
            )
            if phase == "tumor_reference_expression" and sample.sample_role != "Tumor":
                continue
            path = (
                Path(sample.sj_path)
                if phase == "star_standardization"
                else Path(sample.rsem_gene_path.replace(".genes.results", ".isoforms.results"))
            )
            if key not in previous or file_info(path) != previous[key]:
                raise ValueError(f"Raw sample input changed after source cache: {key}")
        gtf = previous["gencode_gtf"]
        if file_info(gtf["path"]) != gtf:
            raise ValueError("GENCODE truth changed after source cache")
    return metadata


def filter_standardized_star(source, destination, paired, *, threads=1):
    """Stream unchanged source fields in original order and count every retained row."""
    source, destination = Path(source), Path(destination)
    if source.resolve() == destination.resolve() or (
        destination.exists() and os.path.samefile(source, destination)
    ):
        # A hard link to the preserved source is safe only with replacement, never in-place writes.
        if source.resolve() == destination.resolve():
            raise ValueError("Subset destination cannot be the source checkpoint path")
    with source.open(encoding="utf-8", newline="") as handle:
        columns = next(csv.reader(handle, delimiter="\t"))
    # The C parser reads fixed chunks without mapping the 48 GB source into RSS.
    reader = pd.read_csv(
        source,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        chunksize=CSV_BATCH_ROWS,
        memory_map=False,
    )
    temporary = destination.with_suffix(".subset.partial.tsv")
    kept = set(paired.sample_id.astype(str))
    source_rows, output_rows, sample_counts = 0, 0, Counter()
    destination.parent.mkdir(parents=True, exist_ok=True)
    with reader:
        header = True
        for frame in reader:
            source_rows += len(frame)
            if list(frame.columns) != columns:
                raise ValueError("Standardized STAR source columns changed between chunks")
            selected = frame.loc[frame.sample_id.isin(kept)]
            if selected.empty:
                continue
            write_tsv_batch(selected, temporary, append=not header)
            header = False
            output_rows += len(selected)
            sample_counts.update(selected.sample_id.value_counts().to_dict())
    if set(sample_counts) != kept:
        raise ValueError("Filtered standardized STAR does not cover every registered sample")
    if sum(sample_counts.values()) != output_rows:
        raise ValueError("Sample-level STAR row counts do not sum to the filtered source")
    temporary.replace(destination)
    return {
        "row_count": output_rows,
        "source_row_count": source_rows,
        "sample_row_counts": dict(sorted(sample_counts.items())),
        "execution_mode": "validated_source_rows_subset",
        "reader": "pandas_C_chunks_memory_map_false",
        "chunk_rows": CSV_BATCH_ROWS,
    }


def rebuild_reference_scope(
    cache, paired, feature_index, dictionary, output_root, output_files, *, median_tpm=10.0
):
    """Recompute the union after removing whole studies, retaining unchanged study medians."""
    old_manifest = pd.read_csv(
        cache["artifacts"]["tumor_isoform_manifest"]["path"],
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    tumors = paired.loc[
        paired.sample_role.eq("Tumor"), ["study", "patient_id", "sample_id", "rsem_gene_path"]
    ].copy()
    tumors["rsem_isoform_path"] = tumors.rsem_gene_path.str.replace(
        ".genes.results", ".isoforms.results", regex=False
    )
    tumors = tumors.sort_values(["study", "sample_id"]).reset_index(drop=True)
    for study, group in tumors.groupby("study", sort=True):
        old = (
            old_manifest.loc[old_manifest.study.eq(study), tumors.columns]
            .sort_values("sample_id")
            .reset_index(drop=True)
        )
        new = group.sort_values("sample_id").reset_index(drop=True)
        pd.testing.assert_frame_equal(old, new, check_dtype=False)
    medians = pd.read_csv(
        cache["artifacts"]["transcript_study_medians"]["path"], sep="\t", keep_default_na=False
    )
    expected = feature_index.loc[
        feature_index.feature.eq("transcript")
        & feature_index.gene_type.eq("protein_coding")
        & feature_index.transcript_type.eq("protein_coding")
        & ~feature_index.chromosome.isin(["chrM", "MT", "M"]),
        REFERENCE_BASE_FIELDS,
    ]
    pd.testing.assert_frame_equal(
        medians[REFERENCE_BASE_FIELDS].sort_values("transcript_id").reset_index(drop=True),
        expected.sort_values("transcript_id").reset_index(drop=True),
        check_dtype=False,
    )
    studies = sorted(tumors.study.unique())
    median_columns = [f"median_TPM_{study}" for study in studies]
    medians = (
        medians[REFERENCE_BASE_FIELDS + median_columns]
        .copy()
        .sort_values("transcript_id")
        .reset_index(drop=True)
    )
    pass_columns = []
    for study in studies:
        column = f"pass_{study}"
        medians[column] = medians[f"median_TPM_{study}"].ge(median_tpm)
        pass_columns.append(column)
    medians["n_studies_median_ge10"] = medians[pass_columns].sum(axis=1)
    medians["pass_any_study"] = medians[pass_columns].any(axis=1)
    medians = medians[
        REFERENCE_BASE_FIELDS
        + [name for study in studies for name in (f"median_TPM_{study}", f"pass_{study}")]
        + ["n_studies_median_ge10", "pass_any_study"]
    ]
    selected = medians.loc[medians.pass_any_study].copy()
    junction_map = dictionary.merge(
        selected[["transcript_id", "gene_id"]],
        on=["transcript_id", "gene_id"],
        how="inner",
        validate="many_to_one",
    )
    physical = (
        junction_map[REFERENCE_COORDINATES]
        .drop_duplicates()
        .sort_values(REFERENCE_COORDINATES)
        .reset_index(drop=True)
    )
    physical["junction_id"] = (
        "SJ_"
        + physical.chromosome
        + "_"
        + physical.intron_start_1based.astype(str)
        + "_"
        + physical.intron_end_1based.astype(str)
        + "_"
        + physical.strand.map({"+": "plus", "-": "minus"})
    )
    outputs = dict(zip(output_files, [tumors, medians, selected, junction_map, physical]))
    Path(output_root).mkdir(parents=True, exist_ok=True)
    for key, frame in outputs.items():
        frame.to_csv(Path(output_root) / output_files[key], sep="\t", index=False)
    return {
        "reference_expression_study_sample_counts": tumors.groupby("study").size().to_dict(),
        "reference_expression_rule": "any_tumor_study_median_TPM>=10",
        "reference_expression_workers": 1,
        "reference_scope_row_counts": {key: len(frame) for key, frame in outputs.items()},
        "source_median_reuse": "remaining_whole_studies_sample_and_RSEM_identity_unchanged",
        "source_median_run_id": cache["source_run_id"],
    }


def load_sample_counts(connection, cache_root, paired):
    """Prove complete junction coverage, then filter raw counts by current samples."""
    cache_root = Path(cache_root)
    counts = str(cache_root / "sample_counts.parquet").replace("'", "''")
    coverage = str(cache_root / "relevant_junctions.parquet").replace("'", "''")
    missing = connection.execute(
        f"SELECT COUNT(*) FROM relevant_junctions r ANTI JOIN read_parquet('{coverage}') c USING (junction_id)"
    ).fetchone()[0]
    if missing:
        raise ValueError(
            f"New target/reference junctions absent from complete source-count coverage: {missing}"
        )
    connection.register("current_registered_samples", paired[["sample_id", "sample_role"]])
    role_conflicts = connection.execute(
        f"SELECT COUNT(*) FROM read_parquet('{counts}') c JOIN current_registered_samples s USING (sample_id) WHERE c.sample_role<>s.sample_role"
    ).fetchone()[0]
    if role_conflicts:
        raise ValueError("Cached source-count sample role changed")
    connection.execute(f"""CREATE TABLE sample_relevant_counts AS
        SELECT c.sample_id, c.sample_role, c.junction_id, c.unique_junction_reads
        FROM read_parquet('{counts}') c JOIN current_registered_samples s USING(sample_id)
        JOIN relevant_junctions r USING(junction_id)""")


def write_tsv_batch(frame, path, *, append=False):
    """Use the existing Polars runtime, preserving pandas boolean and missing-value text."""
    object_columns = [
        name
        for name in frame
        if pd.api.types.is_object_dtype(frame[name].dtype)
        or isinstance(frame[name].dtype, pd.api.extensions.ExtensionDtype)
    ]
    numeric = frame.drop(columns=object_columns)
    converted = (
        pl.from_pandas(numeric, include_index=False, nan_to_null=True)
        if len(numeric.columns)
        else pl.DataFrame()
    )
    if object_columns:
        series = [
            pl.Series(
                name,
                frame[name].astype(object).where(frame[name].notna(), None).tolist(),
                nan_to_null=True,
            )
            for name in object_columns
        ]
        converted = (
            converted.with_columns(series) if len(numeric.columns) else pl.DataFrame(series)
        ).select(frame.columns.tolist())
    boolean_columns = [name for name, dtype in converted.schema.items() if dtype == pl.Boolean]
    if boolean_columns:
        converted = converted.with_columns(
            pl.col(boolean_columns).cast(pl.String).str.to_titlecase()
        )
    with Path(path).open("ab" if append else "wb") as handle:
        converted.write_csv(
            handle, separator="\t", include_header=not append, line_terminator="\n", null_value=""
        )
