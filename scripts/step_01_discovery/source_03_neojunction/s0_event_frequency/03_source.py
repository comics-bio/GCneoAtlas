#!/usr/bin/env python3
# Biological logic | Neojunctions | S0 Event frequency
# Match tumor and normal STAR observations within patients, standardize strand and
# one-based closed intron coordinates, and compare the junction against exact
# adjacent exon boundaries in GENCODE.
# Preserve zero-support patients in the paired population used to calculate recurrence.

"""03: Splicing S0 STAR-SJ, pair-manifest, and GTF-truth input preparation."""

from __future__ import annotations

import gzip
import json
import logging
import multiprocessing
import os
import re
import shutil
import stat
import sys
import uuid
from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import dataclass
from datetime import datetime, timezone
from importlib import import_module
from pathlib import Path
from typing import Iterable, Mapping

import duckdb
import pandas as pd
import polars as pl

# ============================================================
# Script: 03_source.py
# Purpose: Standardize paired STAR SJ inputs and GENCODE v49 annotation truth.
# Input: Splicing source/reference manifests and GTEx tissue policy.
# Output: See OUTPUT_FILES in the PARAMETERS section.
# Env: Python 3.10+, pandas
# Author: Junhao Huang
# Date: 2026-07-12
# ============================================================

# ======================== PARAMETERS ========================
RUN_MODE = "check"  # check or execute
SCRIPT_DIR = Path(__file__).resolve().parent
SPLICING_SCRIPT_ROOT = SCRIPT_DIR.parent
PROJECT_ROOT = SPLICING_SCRIPT_ROOT.parents[2]
PUBLICATION_ROOT = PROJECT_ROOT / "02_publication_mainline" / "03_splicing"
OUTPUT_ROOT = PUBLICATION_ROOT / "02_output" / "01_source_standardization" / "sj_source"
STAGE_ROOT = OUTPUT_ROOT.parent
DONE_MARKER = STAGE_ROOT / ".done"
OUTPUT_FILES = {
    "run_metadata": "00_run_metadata.tsv",
    "paired_sample_manifest": "01_paired_sample_manifest.tsv",
    "star_sj_standardized": "02_star_sj_standardized.tsv",
    "gencode_sj_dictionary": "03_gencode_v49_sj_dictionary.tsv",
    "annotation_discordance": "04_sj_annotation_discordance.tsv",
    "gene_transcript_index": "05_gene_transcript_index.tsv",
    "gtex_sample_tissue_manifest": "06_gtex_sample_tissue_manifest.tsv",
    "input_manifest": "07_input_manifest.tsv",
    "s1_qc": "08_s1_qc.tsv",
}
TEXT_ENCODING = "utf-8"
STAR_COLUMN_COUNT = 9
STAR_COLUMNS = (
    "chromosome",
    "intron_start_1based",
    "intron_end_1based",
    "star_strand_code",
    "intron_motif_code",
    "star_annotation_audit",
    "unique_junction_reads",
    "multimapping_junction_reads",
    "maximum_splice_overhang",
)
STAR_STRAND = {0: ".", 1: "+", 2: "-"}
STAR_PROGRESS_EVERY_SAMPLES = 1
# Formal 64-sample benchmark and RSS evidence approved at most four workers.
MAX_STAR_STANDARDIZATION_WORKERS = 4
PAIR_REQUIRED_COLUMNS = {
    "patient_id",
    "sample_id",
    "sample_role",
    "study",
    "sj_path",
    "rsem_gene_path",
}
GTEX_METADATA_COLUMNS = {"SAMPID", "SMTS", "SMTSD"}
GTF_FEATURES = {"transcript", "exon", "CDS"}
PROTEIN_CODING_VALUE = "protein_coding"
MISSING_PATH_VALUES = {"", "NA", "N/A", "nan", "None"}
HASH_CHUNK_BYTES = 1024 * 1024
# ============================================================

StarJunctionKey = tuple[str, str, int, int]
StarAnnotationCategory = tuple[str, str]
_STAR_WORKER_ANNOTATED_KEYS: set[StarJunctionKey] | None = None


@dataclass(frozen=True)
class _StarShardTask:
    """One manifest-ordered, independently standardizable STAR input."""

    manifest_ordinal: int
    study: str
    patient_id: str
    sample_id: str
    sample_role: str
    sj_path: str
    shard_path: str
    include_header: bool


@dataclass(frozen=True)
class _StarShardResult:
    """Small worker result; large standardized rows remain in the shard file."""

    manifest_ordinal: int
    sample_id: str
    shard_path: str
    row_count: int
    ambiguous_strand_rows: int
    category_row_counts: dict[StarAnnotationCategory, int]
    category_junction_sets: dict[StarAnnotationCategory, frozenset[StarJunctionKey]]
    category_samples: frozenset[StarAnnotationCategory]


def _initialize_star_shard_worker(
    annotated_keys: set[StarJunctionKey],
) -> None:
    """Install immutable annotation truth once in each worker process."""
    global _STAR_WORKER_ANNOTATED_KEYS
    _STAR_WORKER_ANNOTATED_KEYS = annotated_keys


if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
_io = import_module("01_io")
read_tsv = _io.read_tsv
require_columns = _io.require_columns
resolve_run_mode = _io.resolve_run_mode
write_done_marker = _io.write_done_marker
write_tsv_atomic = _io.write_tsv_atomic

RUN_MODE = resolve_run_mode(RUN_MODE)


def parse_gtf_attributes(attribute_text: str) -> dict[str, str]:
    """Parse quoted GTF attributes while preserving identifier versions."""
    attributes: dict[str, str] = {}
    for item in attribute_text.strip().strip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        match = re.fullmatch(r"([^\s]+)\s+(?:\"(.*)\"|([^\s\"]+))", item)
        if not match:
            raise ValueError(f"malformed GTF attribute: {item}")
        key, quoted_value, unquoted_value = match.groups()
        value = quoted_value if quoted_value is not None else unquoted_value
        attributes[key] = value
    return attributes


def gtf_intron_key(
    first_exon: Mapping[str, object],
    second_exon: Mapping[str, object],
) -> tuple[str, str, int, int]:
    """Return a 1-based inclusive intron key for adjacent transcript exons."""
    chromosome = str(first_exon["chromosome"])
    strand = str(first_exon["strand"])
    if chromosome != str(second_exon["chromosome"]):
        raise ValueError("adjacent exons must share a chromosome")
    if strand != str(second_exon["strand"]) or strand not in {"+", "-"}:
        raise ValueError("adjacent exons must share a valid strand")
    lower, upper = sorted((first_exon, second_exon), key=lambda row: int(row["start"]))
    intron_start = int(lower["end"]) + 1
    intron_end = int(upper["start"]) - 1
    if intron_end < intron_start:
        raise ValueError("adjacent exons overlap or touch")
    return chromosome, strand, intron_start, intron_end


def _gtf_row(
    fields: list[str],
    attributes: Mapping[str, str],
) -> dict[str, object]:
    """Normalize one GTF transcript, exon, or CDS record."""
    return {
        "chromosome": fields[0],
        "source": fields[1],
        "feature": fields[2],
        "start": int(fields[3]),
        "end": int(fields[4]),
        "strand": fields[6],
        "phase": fields[7],
        "gene_id": attributes.get("gene_id", ""),
        "transcript_id": attributes.get("transcript_id", ""),
        "gene_name": attributes.get("gene_name", ""),
        "gene_type": attributes.get("gene_type", attributes.get("gene_biotype", "")),
        "transcript_type": attributes.get(
            "transcript_type", attributes.get("transcript_biotype", "")
        ),
        "exon_number": attributes.get("exon_number", ""),
    }


def _join_unique(values: Iterable[object]) -> str:
    """Join distinct nonblank values in deterministic lexical order."""
    return ";".join(sorted({str(value) for value in values if str(value)}))


def build_gtf_indices(
    gtf_path: Path,
    *,
    include_junction_lineages: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame] | tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build all-biotype SJ truth and a protein-coding feature index.

    The optional transcript-junction relation is also all-biotype.  It lets
    formal S0 use the comprehensive GTF for annotation truth without widening
    the protein-coding feature index used for lineage and projection.
    """
    if not gtf_path.is_file():
        raise FileNotFoundError(f"required GTF not found: {gtf_path}")
    feature_rows: list[dict[str, object]] = []
    transcript_exons: dict[str, list[dict[str, object]]] = defaultdict(list)
    opener = gzip.open if gtf_path.suffix == ".gz" else open
    with opener(gtf_path, "rt", encoding=TEXT_ENCODING) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"GTF line {line_number} does not have 9 columns")
            if fields[2] not in GTF_FEATURES:
                continue
            attributes = parse_gtf_attributes(fields[8])
            row = _gtf_row(fields, attributes)
            if not row["gene_id"] or not row["transcript_id"]:
                raise ValueError(f"GTF line {line_number} lacks versioned gene/transcript identity")
            feature_rows.append(row)
            if row["feature"] == "exon":
                transcript_exons[str(row["transcript_id"])].append(row)

    junction_rows: list[dict[str, object]] = []
    for transcript_id, exons in transcript_exons.items():
        strands = {str(exon["strand"]) for exon in exons}
        if len(strands) != 1:
            raise ValueError(f"transcript {transcript_id} has inconsistent strands")
        reverse = next(iter(strands)) == "-"
        ordered = sorted(exons, key=lambda row: int(row["start"]), reverse=reverse)
        for first_exon, second_exon in zip(ordered, ordered[1:], strict=False):
            chromosome, strand, intron_start, intron_end = gtf_intron_key(first_exon, second_exon)
            junction_rows.append(
                {
                    "chromosome": chromosome,
                    "strand": strand,
                    "intron_start_1based": intron_start,
                    "intron_end_1based": intron_end,
                    "gene_id": first_exon["gene_id"],
                    "transcript_id": transcript_id,
                    "gene_name": first_exon["gene_name"],
                    "gene_type": first_exon["gene_type"],
                    "transcript_type": first_exon["transcript_type"],
                }
            )

    junction_columns = [
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "gene_ids",
        "transcript_ids",
        "gene_names",
        "gene_types",
        "transcript_types",
    ]
    junction_lineage_columns = [
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "gene_id",
        "gene_name",
        "transcript_id",
        "gene_type",
        "transcript_type",
    ]
    if junction_rows:
        raw_junctions = pd.DataFrame(junction_rows)
        junction_lineages = (
            raw_junctions[junction_lineage_columns]
            .drop_duplicates()
            .sort_values(
                [
                    "chromosome",
                    "strand",
                    "intron_start_1based",
                    "intron_end_1based",
                    "gene_id",
                    "transcript_id",
                ],
                kind="stable",
            )
            .reset_index(drop=True)
        )
        key_columns = [
            "chromosome",
            "strand",
            "intron_start_1based",
            "intron_end_1based",
        ]
        aggregates = {
            "gene_id": _join_unique,
            "transcript_id": _join_unique,
            "gene_name": _join_unique,
            "gene_type": _join_unique,
            "transcript_type": _join_unique,
        }
        sj_dictionary = (
            raw_junctions.groupby(key_columns, as_index=False, sort=True)
            .agg(aggregates)
            .rename(
                columns={
                    "gene_id": "gene_ids",
                    "transcript_id": "transcript_ids",
                    "gene_name": "gene_names",
                    "gene_type": "gene_types",
                    "transcript_type": "transcript_types",
                }
            )
        )
        sj_dictionary = sj_dictionary[junction_columns]
    else:
        sj_dictionary = pd.DataFrame(columns=junction_columns)
        junction_lineages = pd.DataFrame(columns=junction_lineage_columns)

    feature_index = pd.DataFrame(feature_rows)
    if feature_index.empty:
        feature_index = pd.DataFrame(
            columns=[
                "chromosome",
                "source",
                "feature",
                "start",
                "end",
                "strand",
                "phase",
                "gene_id",
                "transcript_id",
                "gene_name",
                "gene_type",
                "transcript_type",
                "exon_number",
            ]
        )
    else:
        feature_index = feature_index.loc[
            (feature_index["gene_type"] == PROTEIN_CODING_VALUE)
            & (feature_index["transcript_type"] == PROTEIN_CODING_VALUE)
            & ~feature_index["chromosome"].isin(["chrM", "MT", "M"])
        ].copy()
        feature_index = feature_index.sort_values(
            ["gene_id", "transcript_id", "start", "end", "feature"],
            kind="stable",
        ).reset_index(drop=True)
    if include_junction_lineages:
        return sj_dictionary, feature_index, junction_lineages
    return sj_dictionary, feature_index


def _annotation_key(row: Mapping[str, object]) -> tuple[str, str, int, int]:
    """Normalize a junction-like mapping to the frozen annotation key."""
    return (
        str(row["chromosome"]),
        str(row["strand"]),
        int(row["intron_start_1based"]),
        int(row["intron_end_1based"]),
    )


def classify_gtf_annotation(
    row: Mapping[str, object],
    annotated_keys: set[tuple[str, str, int, int]],
) -> str:
    """Classify annotation exclusively from the GTF-derived truth set."""
    return "gtf_annotated" if _annotation_key(row) in annotated_keys else "gtf_unannotated"


def parse_star_sj_file(
    path: Path,
    sample_id: str,
    patient_id: str,
    sample_role: str,
    study: str,
) -> pd.DataFrame:
    """Parse one exact STAR SJ file with vectorized validation and stable lineage."""
    if not path.is_file():
        raise FileNotFoundError(f"required STAR SJ file not found: {path}")
    if path.stat().st_size == 0:
        raise ValueError(f"STAR SJ file is empty: {path}")
    resolved_source = str(path.resolve())
    connection = duckdb.connect()
    try:
        connection.execute("SET threads = 1")
        connection.execute("SET preserve_insertion_order = true")
        try:
            connection.execute(
                """
                CREATE TEMP TABLE star_source AS
                SELECT
                    CAST(row_number() OVER () AS BIGINT) AS source_record_line_number,
                    *
                FROM read_csv(
                    ?,
                    delim = '\t',
                    header = false,
                    parallel = false,
                    strict_mode = true,
                    null_padding = false,
                    columns = {
                        'chromosome': 'VARCHAR',
                        'intron_start_1based': 'BIGINT',
                        'intron_end_1based': 'BIGINT',
                        'star_strand_code': 'BIGINT',
                        'intron_motif_code': 'BIGINT',
                        'star_annotation_audit': 'BIGINT',
                        'unique_junction_reads': 'BIGINT',
                        'multimapping_junction_reads': 'BIGINT',
                        'maximum_splice_overhang': 'BIGINT'
                    }
                )
                """,
                [str(path)],
            )
        except duckdb.Error as error:
            raise ValueError(
                f"STAR SJ file must contain exactly 9 typed columns: {path}"
            ) from error
        checks = connection.execute("""
            SELECT
                count(*) AS row_count,
                count(*) FILTER (
                    WHERE chromosome IS NULL OR trim(chromosome) = ''
                       OR chromosome <> trim(chromosome)
                ) AS invalid_chromosome_rows,
                count(*) FILTER (
                    WHERE intron_start_1based < 1
                       OR intron_end_1based < intron_start_1based
                ) AS invalid_interval_rows,
                count(*) FILTER (WHERE star_strand_code NOT IN (0, 1, 2))
                    AS invalid_strand_rows,
                count(*) FILTER (WHERE intron_motif_code NOT BETWEEN 0 AND 6)
                    AS invalid_motif_rows,
                count(*) FILTER (WHERE star_annotation_audit NOT IN (0, 1))
                    AS invalid_annotation_rows,
                count(*) FILTER (
                    WHERE unique_junction_reads < 0
                       OR multimapping_junction_reads < 0
                       OR maximum_splice_overhang < 0
                ) AS invalid_count_rows
            FROM star_source
            """).fetchone()
        if int(checks[0]) == 0:
            raise ValueError(f"STAR SJ file is empty: {path}")
        if int(checks[1]) > 0:
            raise ValueError(f"STAR SJ chromosome values must be nonblank and trimmed: {path}")
        if int(checks[2]) > 0:
            raise ValueError(
                f"STAR SJ intron intervals must be 1-based closed and ascending: {path}"
            )
        if int(checks[3]) > 0:
            raise ValueError(f"unknown STAR strand codes: {path}")
        if int(checks[4]) > 0:
            raise ValueError(f"STAR SJ motif codes must be within 0-6: {path}")
        if int(checks[5]) > 0:
            raise ValueError(f"STAR SJ annotation codes must be 0 or 1: {path}")
        if int(checks[6]) > 0:
            raise ValueError(f"STAR SJ count and overhang fields must be nonnegative: {path}")
        duplicate = connection.execute("""
            SELECT
                chromosome,
                star_strand_code,
                intron_start_1based,
                intron_end_1based
            FROM star_source
            GROUP BY ALL
            HAVING count(*) > 1
            LIMIT 1
            """).fetchone()
        if duplicate is not None:
            raise ValueError(
                "STAR SJ rows must be unique within a sample by chromosome, strand, and intron interval: "
                f"{path}"
            )
        table = connection.execute(
            """
            SELECT
                ? AS study,
                ? AS patient_id,
                ? AS sample_id,
                ? AS sample_role,
                'SJREC_' || substr(
                    sha256(
                        ? || chr(31) || chromosome || chr(31)
                        || CAST(star_strand_code AS VARCHAR) || chr(31)
                        || CAST(intron_start_1based AS VARCHAR) || chr(31)
                        || CAST(intron_end_1based AS VARCHAR)
                    ),
                    1,
                    24
                ) AS source_record_locator,
                CASE star_strand_code
                    WHEN 0 THEN '.'
                    WHEN 1 THEN '+'
                    WHEN 2 THEN '-'
                END AS strand,
                ? AS source_file,
                source_record_line_number,
                chromosome,
                intron_start_1based,
                intron_end_1based,
                star_strand_code,
                intron_motif_code,
                star_annotation_audit,
                unique_junction_reads,
                multimapping_junction_reads,
                maximum_splice_overhang
            FROM star_source
            ORDER BY source_record_line_number
            """,
            [
                str(study),
                str(patient_id),
                str(sample_id),
                str(sample_role),
                str(sample_id),
                resolved_source,
            ],
        ).fetchdf()
    finally:
        connection.close()
    return table


def _star_annotation_categories(
    table: pd.DataFrame,
    annotated_keys: set[StarJunctionKey],
) -> tuple[
    dict[StarAnnotationCategory, int],
    dict[StarAnnotationCategory, set[StarJunctionKey]],
]:
    """Annotate one parsed STAR table and summarize its exact categories."""
    keys = list(
        zip(
            table["chromosome"],
            table["strand"],
            table["intron_start_1based"],
            table["intron_end_1based"],
            strict=True,
        )
    )
    table["gtf_annotation_status"] = [
        "gtf_annotated" if key in annotated_keys else "gtf_unannotated" for key in keys
    ]
    star_states = table["star_annotation_audit"].map(
        lambda value: "star_annotated" if int(value) == 1 else "star_unannotated"
    )
    row_counts: dict[StarAnnotationCategory, int] = defaultdict(int)
    junction_sets: dict[StarAnnotationCategory, set[StarJunctionKey]] = defaultdict(set)
    for gtf_state, star_state, junction_key in zip(
        table["gtf_annotation_status"], star_states, keys, strict=True
    ):
        category = (str(gtf_state), str(star_state))
        row_counts[category] += 1
        junction_sets[category].add(junction_key)
    return dict(row_counts), dict(junction_sets)


def _write_star_shard(task: _StarShardTask) -> _StarShardResult:
    """Standardize and atomically write one manifest-ordered data shard."""
    annotated_keys = _STAR_WORKER_ANNOTATED_KEYS
    if annotated_keys is None:
        raise RuntimeError("STAR shard worker is missing annotation truth")
    table = parse_star_sj_file(
        Path(task.sj_path),
        sample_id=task.sample_id,
        patient_id=task.patient_id,
        sample_role=task.sample_role,
        study=task.study,
    )
    row_counts, junction_sets = _star_annotation_categories(table, annotated_keys)
    shard_path = Path(task.shard_path)
    temporary = shard_path.with_name(f"{shard_path.name}.part.{os.getpid()}")
    if temporary.exists():
        temporary.unlink()
    try:
        pl.from_pandas(table, include_index=False).write_csv(
            temporary,
            separator="\t",
            include_header=task.include_header,
            line_terminator="\n",
        )
        temporary.replace(shard_path)
    except BaseException:
        if temporary.exists():
            temporary.unlink()
        if shard_path.exists():
            shard_path.unlink()
        raise
    return _StarShardResult(
        manifest_ordinal=task.manifest_ordinal,
        sample_id=task.sample_id,
        shard_path=str(shard_path),
        row_count=len(table),
        ambiguous_strand_rows=int(table["strand"].eq(".").sum()),
        category_row_counts=row_counts,
        category_junction_sets={
            category: frozenset(keys) for category, keys in junction_sets.items()
        },
        category_samples=frozenset(row_counts),
    )


def _star_parallel_context():
    """Start clean workers without inheriting the terminal/log reporter thread."""
    methods = multiprocessing.get_all_start_methods()
    return multiprocessing.get_context("forkserver" if "forkserver" in methods else "spawn")


def _remove_star_shard_directory(shard_directory: Path, output_path: Path) -> None:
    """Remove only the uniquely owned shard directory for this output."""
    resolved_directory = shard_directory.resolve()
    resolved_parent = output_path.parent.resolve()
    expected_prefix = f".{output_path.name}.shards-"
    if resolved_directory.parent != resolved_parent or not resolved_directory.name.startswith(
        expected_prefix
    ):
        raise RuntimeError("Refusing to remove an unowned STAR shard directory")
    if resolved_directory.exists():
        shutil.rmtree(resolved_directory)


def _validate_star_shard_result(
    result: _StarShardResult,
    task: _StarShardTask,
    shard_directory: Path,
) -> Path:
    """Fail closed before appending one worker-created shard."""
    if result.manifest_ordinal != task.manifest_ordinal or result.sample_id != task.sample_id:
        raise RuntimeError("STAR shard result does not match its manifest task")
    expected_path = Path(task.shard_path).resolve()
    reported_path = Path(result.shard_path)
    shard_path = reported_path.resolve()
    if shard_path != expected_path:
        raise RuntimeError("STAR shard result does not match its expected path")
    if (
        reported_path.is_symlink()
        or shard_path.parent != shard_directory.resolve()
        or not shard_path.is_file()
        or not stat.S_ISREG(shard_path.stat().st_mode)
    ):
        raise RuntimeError("STAR shard is missing, linked, or outside its directory")
    categories = set(result.category_row_counts)
    if (
        shard_path.stat().st_size == 0
        or categories != set(result.category_junction_sets)
        or categories != set(result.category_samples)
        or not categories
        or result.row_count < 1
        or any(
            count < 1 or not result.category_junction_sets[category]
            for category, count in result.category_row_counts.items()
        )
        or sum(result.category_row_counts.values()) != result.row_count
    ):
        raise RuntimeError("STAR shard result has an invalid category summary")
    return shard_path


def _raise_lowest_star_worker_failure(
    submitted: Mapping[object, _StarShardTask],
    validation_failures: Iterable[tuple[_StarShardTask, BaseException]] = (),
) -> None:
    """Raise the lowest manifest-ordinal worker or validation error."""
    failures: list[tuple[_StarShardTask, BaseException]] = []
    for future, task in submitted.items():
        if future.cancelled():
            continue
        try:
            future.result()
        except BaseException as error:
            failures.append((task, error))
    failures.extend(validation_failures)
    if not failures:
        raise RuntimeError("STAR shard worker failure could not be recovered")
    task, error = min(failures, key=lambda item: item[0].manifest_ordinal)
    raise RuntimeError(
        "STAR shard worker failed at "
        f"ordinal={task.manifest_ordinal} sample_id={task.sample_id} "
        f"source={task.sj_path}"
    ) from error


def _append_ready_star_shards(
    ready: dict[int, _StarShardResult],
    tasks: list[_StarShardTask],
    next_to_append: int,
    destination: object,
    shard_directory: Path,
    row_counts: dict[StarAnnotationCategory, int],
    junction_sets: dict[StarAnnotationCategory, set[StarJunctionKey]],
    sample_sets: dict[StarAnnotationCategory, set[str]],
) -> tuple[int, int, int]:
    """Append only manifest-ordered ready shards and delete consumed shards."""
    total_rows = 0
    ambiguous_strand_rows = 0
    while next_to_append in ready:
        result = ready.pop(next_to_append)
        task = tasks[next_to_append]
        shard_path = _validate_star_shard_result(result, task, shard_directory)
        with shard_path.open("rb") as handle:
            shutil.copyfileobj(handle, destination, length=16 * 1024 * 1024)
        for category, count in result.category_row_counts.items():
            row_counts[category] += count
            junction_sets[category].update(result.category_junction_sets[category])
            sample_sets[category].add(result.sample_id)
        total_rows += result.row_count
        ambiguous_strand_rows += result.ambiguous_strand_rows
        shard_path.unlink()
        next_to_append += 1
    return next_to_append, total_rows, ambiguous_strand_rows


def _star_summary_tables(
    paired: pd.DataFrame,
    row_counts: dict[StarAnnotationCategory, int],
    junction_sets: dict[StarAnnotationCategory, set[StarJunctionKey]],
    sample_sets: dict[StarAnnotationCategory, set[str]],
    total_rows: int,
    ambiguous_strand_rows: int,
) -> tuple[dict[str, int], pd.DataFrame]:
    """Build the unchanged STAR summary and discordance tables."""
    categories = sorted(row_counts)
    discordance = pd.DataFrame(
        [
            {
                "gtf_annotation_status": category[0],
                "star_annotation_state": category[1],
                "sample_junction_rows": row_counts[category],
                "unique_junctions": len(junction_sets[category]),
                "unique_samples": len(sample_sets[category]),
            }
            for category in categories
        ]
    )
    return {
        "row_count": total_rows,
        "sample_count": len(paired),
        "ambiguous_strand_rows": ambiguous_strand_rows,
    }, discordance


def _write_standardized_star_sj_serial(
    paired: pd.DataFrame,
    annotated_keys: set[StarJunctionKey],
    output_path: Path,
) -> tuple[dict[str, int], pd.DataFrame]:
    """Run the exact single-process reference path."""
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    if temporary.exists():
        temporary.unlink()
    row_counts: dict[StarAnnotationCategory, int] = defaultdict(int)
    junction_sets: dict[StarAnnotationCategory, set[StarJunctionKey]] = defaultdict(set)
    sample_sets: dict[StarAnnotationCategory, set[str]] = defaultdict(set)
    total_rows = 0
    ambiguous_strand_rows = 0
    try:
        with temporary.open("wb") as destination:
            for sample_number, row in enumerate(paired.itertuples(index=False)):
                table = parse_star_sj_file(
                    Path(row.sj_path),
                    row.sample_id,
                    row.patient_id,
                    row.sample_role,
                    row.study,
                )
                counts, junctions = _star_annotation_categories(table, annotated_keys)
                for category, count in counts.items():
                    row_counts[category] += count
                    junction_sets[category].update(junctions[category])
                    sample_sets[category].add(str(row.sample_id))
                total_rows += len(table)
                ambiguous_strand_rows += int(table["strand"].eq(".").sum())
                pl.from_pandas(table, include_index=False).write_csv(
                    destination,
                    separator="\t",
                    include_header=sample_number == 0,
                    line_terminator="\n",
                )
        if not temporary.is_file():
            raise ValueError("paired manifest did not yield any STAR SJ rows")
        temporary.replace(output_path)
    finally:
        if temporary.exists():
            temporary.unlink()
    return _star_summary_tables(
        paired,
        row_counts,
        junction_sets,
        sample_sets,
        total_rows,
        ambiguous_strand_rows,
    )


def _write_standardized_star_sj_parallel(
    paired: pd.DataFrame,
    annotated_keys: set[StarJunctionKey],
    output_path: Path,
    workers: int,
) -> tuple[dict[str, int], pd.DataFrame]:
    """Use the validated bounded process-shard scheduler and manifest order."""
    temporary = output_path.with_suffix(output_path.suffix + ".tmp")
    if temporary.exists():
        temporary.unlink()
    shard_directory = output_path.parent / (f".{output_path.name}.shards-{uuid.uuid4().hex}")
    shard_directory.mkdir(parents=False, exist_ok=False)
    resolved_shard_directory = shard_directory.resolve()
    tasks = [
        _StarShardTask(
            manifest_ordinal=ordinal,
            study=str(row.study),
            patient_id=str(row.patient_id),
            sample_id=str(row.sample_id),
            sample_role=str(row.sample_role),
            sj_path=str(row.sj_path),
            shard_path=str(resolved_shard_directory / f"{ordinal:06d}.tsv"),
            include_header=ordinal == 0,
        )
        for ordinal, row in enumerate(paired.itertuples(index=False))
    ]
    row_counts: dict[StarAnnotationCategory, int] = defaultdict(int)
    junction_sets: dict[StarAnnotationCategory, set[StarJunctionKey]] = defaultdict(set)
    sample_sets: dict[StarAnnotationCategory, set[str]] = defaultdict(set)
    total_rows = 0
    ambiguous_strand_rows = 0
    window_size = 2 * workers
    next_to_submit = 0
    next_to_append = 0
    last_progress = 0
    in_flight = {}
    submitted = {}
    ready: dict[int, _StarShardResult] = {}
    executor: ProcessPoolExecutor | None = None
    published = False
    try:
        executor = ProcessPoolExecutor(
            max_workers=workers,
            mp_context=_star_parallel_context(),
            initializer=_initialize_star_shard_worker,
            initargs=(annotated_keys,),
        )
        with temporary.open("wb") as destination:
            while next_to_append < len(tasks):
                while next_to_submit < len(tasks) and len(in_flight) + len(ready) < window_size:
                    task = tasks[next_to_submit]
                    future = executor.submit(_write_star_shard, task)
                    in_flight[future] = task
                    submitted[future] = task
                    next_to_submit += 1
                if not in_flight:
                    raise RuntimeError("STAR shard scheduler lost an unappended task")
                completed, _pending = wait(in_flight, return_when=FIRST_COMPLETED)
                validation_failures = []
                for future in completed:
                    task = in_flight.pop(future)
                    try:
                        result = future.result()
                    except BaseException:
                        continue
                    try:
                        _validate_star_shard_result(result, task, shard_directory)
                    except BaseException as error:
                        validation_failures.append((task, error))
                        continue
                    ready[result.manifest_ordinal] = result
                if validation_failures or any(
                    future.done() and not future.cancelled() and future.exception() is not None
                    for future in submitted
                ):
                    for future in in_flight:
                        future.cancel()
                    executor.shutdown(wait=True, cancel_futures=True)
                    executor = None
                    _raise_lowest_star_worker_failure(submitted, validation_failures)
                next_to_append, rows, ambiguous = _append_ready_star_shards(
                    ready,
                    tasks,
                    next_to_append,
                    destination,
                    shard_directory,
                    row_counts,
                    junction_sets,
                    sample_sets,
                )
                total_rows += rows
                ambiguous_strand_rows += ambiguous
                if (
                    next_to_append - last_progress >= STAR_PROGRESS_EVERY_SAMPLES
                    or next_to_append == len(tasks)
                ):
                    print(
                        json.dumps(
                            {
                                "phase": "source_standardization_progress",
                                "completed_samples": next_to_append,
                                "total_samples": len(tasks),
                            },
                            sort_keys=True,
                        ),
                        flush=True,
                    )
                    last_progress = next_to_append
            if next_to_submit != len(tasks) or in_flight or ready:
                raise RuntimeError("STAR shard scheduler did not close the manifest window")
        executor.shutdown(wait=True)
        executor = None
        temporary.replace(output_path)
        published = True
    except BaseException:
        if executor is not None:
            for future in in_flight:
                future.cancel()
            executor.shutdown(wait=True, cancel_futures=True)
        raise
    finally:
        if not published and temporary.exists():
            temporary.unlink()
        _remove_star_shard_directory(shard_directory, output_path)
    return _star_summary_tables(
        paired,
        row_counts,
        junction_sets,
        sample_sets,
        total_rows,
        ambiguous_strand_rows,
    )


def write_standardized_star_sj(
    paired: pd.DataFrame,
    annotated_keys: set[StarJunctionKey],
    output_path: Path,
    *,
    workers: int = 1,
) -> tuple[dict[str, int], pd.DataFrame]:
    """Standardize STAR files using the validated bounded worker design."""
    required = {"study", "patient_id", "sample_id", "sample_role", "sj_path"}
    require_columns(paired, required, "standardized paired sample manifest")
    if paired.empty:
        raise ValueError("paired manifest did not yield any STAR SJ rows")
    workers = int(workers)
    if workers < 1 or workers > MAX_STAR_STANDARDIZATION_WORKERS:
        raise ValueError(
            f"STAR standardization workers must be within 1-{MAX_STAR_STANDARDIZATION_WORKERS}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if workers == 1:
        return _write_standardized_star_sj_serial(paired, annotated_keys, output_path)
    return _write_standardized_star_sj_parallel(
        paired, annotated_keys, output_path, min(workers, len(paired))
    )


def _normalize_missing_path(value: object) -> str:
    """Normalize manifest path values without inventing absent paths."""
    text = str(value).strip()
    return "" if text in MISSING_PATH_VALUES else text


def _canonical_manifest_path(value: object) -> str:
    """Return a symlink-resolved path solely for exact input uniqueness checks."""
    text = _normalize_missing_path(value)
    if not text:
        return ""
    try:
        return str(Path(text).expanduser().resolve(strict=False))
    except OSError as error:
        raise ValueError(f"Cannot resolve paired manifest path: {text}") from error


def validate_and_standardize_paired_manifest(table: pd.DataFrame) -> pd.DataFrame:
    """Require exactly one tumor and one matched normal per patient."""
    require_columns(table, PAIR_REQUIRED_COLUMNS, "paired sample manifest")
    renamed = table.copy()
    for column in ["patient_id", "sample_id", "sample_role", "study", "sj_path"]:
        renamed[column] = renamed[column].astype(str).str.strip()
    renamed["sample_role"] = renamed["sample_role"].str.title()
    renamed["rsem_gene_path"] = renamed["rsem_gene_path"].map(_normalize_missing_path)
    renamed["sj_path"] = renamed["sj_path"].map(_normalize_missing_path)
    if renamed["sample_id"].duplicated().any():
        raise ValueError("one tumor and one normal required: duplicate sample ID")
    if (renamed["patient_id"] == "").any() or (renamed["sample_id"] == "").any():
        raise ValueError("one tumor and one normal required: blank identity")
    if set(renamed["sample_role"]) - {"Tumor", "Normal"}:
        raise ValueError("one tumor and one normal required: invalid sample role")
    counts = renamed.groupby(["patient_id", "sample_role"]).size().unstack(fill_value=0)
    if (
        set(counts.columns) != {"Tumor", "Normal"}
        or not ((counts["Tumor"] == 1) & (counts["Normal"] == 1)).all()
    ):
        raise ValueError("one tumor and one normal required for every patient")
    if (renamed["sj_path"] == "").any():
        raise ValueError("paired sample manifest contains missing SJ paths")
    canonical_sj_paths = renamed["sj_path"].map(_canonical_manifest_path)
    if canonical_sj_paths.duplicated().any():
        raise ValueError("one tumor and one normal required: duplicate resolved SJ path")
    tumor_missing_tpm = (renamed["sample_role"] == "Tumor") & (renamed["rsem_gene_path"] == "")
    if tumor_missing_tpm.any():
        raise ValueError("tumor sample is missing TPM lineage")
    retained = [
        "study",
        "patient_id",
        "sample_id",
        "sample_role",
        "sj_path",
        "rsem_gene_path",
    ]
    optional = [column for column in renamed.columns if column not in retained]
    normalized = renamed[retained + optional].copy()
    role_order = pd.Categorical(
        normalized["sample_role"], categories=["Tumor", "Normal"], ordered=True
    )
    normalized = (
        normalized.assign(_role_order=role_order)
        .sort_values(["patient_id", "_role_order"], kind="stable")
        .drop(columns="_role_order")
        .reset_index(drop=True)
    )
    return normalized


def build_gtex_tissue_manifests(
    matrix_sample_ids: Iterable[str],
    metadata: pd.DataFrame,
    policy: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Map GTEx matrix samples exactly and report parent-tissue coverage."""
    require_columns(metadata, GTEX_METADATA_COLUMNS, "GTEx sample metadata")
    require_columns(
        policy,
        {
            "source_tissue",
            "expected_metadata_parent_tissue",
            "parent_tissue",
            "positive_samples_to_exclude",
            "action",
            "flag_field",
        },
        "GTEx tissue policy",
    )
    if metadata["SAMPID"].duplicated().any():
        raise ValueError("GTEx metadata contains duplicate SAMPID values")
    if policy["source_tissue"].duplicated().any():
        raise ValueError("GTEx policy contains duplicate source tissues")
    sample_ids = [str(value) for value in matrix_sample_ids]
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError("GTEx junction matrix contains duplicate sample IDs")
    metadata_index = metadata.set_index("SAMPID", drop=False)
    missing_samples = sorted(set(sample_ids) - set(metadata_index.index))
    if missing_samples:
        raise ValueError(f"GTEx samples missing exact metadata mapping: {missing_samples[:5]}")
    selected = metadata_index.loc[sample_ids, ["SAMPID", "SMTS", "SMTSD"]].copy()
    selected = selected.rename(
        columns={
            "SAMPID": "sample_id",
            "SMTS": "metadata_parent_tissue",
            "SMTSD": "source_tissue",
        }
    )
    policy_copy = policy.copy()
    sample_manifest = selected.merge(
        policy_copy,
        on="source_tissue",
        how="left",
        validate="many_to_one",
        indicator=True,
    )
    unknown = sample_manifest.loc[
        sample_manifest["_merge"] != "both", "source_tissue"
    ].drop_duplicates()
    if not unknown.empty:
        raise ValueError(f"unknown GTEx tissue: {unknown.tolist()[:5]}")
    sample_manifest = sample_manifest.drop(columns="_merge")
    namespace_drift = sample_manifest[
        sample_manifest["metadata_parent_tissue"]
        != sample_manifest["expected_metadata_parent_tissue"]
    ]
    if not namespace_drift.empty:
        examples = namespace_drift[
            [
                "source_tissue",
                "metadata_parent_tissue",
                "expected_metadata_parent_tissue",
            ]
        ].head()
        raise ValueError(
            "GTEx parent-tissue namespace drift: " + examples.to_dict("records").__repr__()
        )
    sample_manifest = sample_manifest[
        [
            "sample_id",
            "source_tissue",
            "metadata_parent_tissue",
            "parent_tissue",
            "positive_samples_to_exclude",
            "action",
            "flag_field",
        ]
    ]

    parent_policy = policy_copy.groupby("parent_tissue", as_index=False, sort=True).agg(
        positive_samples_to_exclude=(
            "positive_samples_to_exclude",
            _join_unique,
        ),
        action=("action", _join_unique),
        flag_field=("flag_field", _join_unique),
    )
    inconsistent_policy = (
        parent_policy["positive_samples_to_exclude"].astype(str).str.contains(";", regex=False)
        | parent_policy["action"].astype(str).str.contains(";", regex=False)
        | parent_policy["flag_field"].astype(str).str.contains(";", regex=False)
    )
    inconsistent = parent_policy.loc[inconsistent_policy]
    if not inconsistent.empty:
        raise ValueError("GTEx parent tissue has inconsistent policy rows")
    counts = (
        sample_manifest.groupby("parent_tissue", as_index=False)
        .size()
        .rename(columns={"size": "sample_count"})
    )
    coverage = parent_policy.merge(counts, on="parent_tissue", how="left")
    coverage["sample_count"] = coverage["sample_count"].fillna(0).astype(int)
    coverage["evaluation_status"] = coverage["sample_count"].map(
        lambda value: "evaluable" if value > 0 else "not_evaluable_no_samples"
    )
    return sample_manifest.reset_index(drop=True), coverage


def read_gtex_matrix_sample_ids(path: Path) -> list[str]:
    """Read only the GCT header and return exact matrix sample IDs."""
    if not path.is_file():
        raise FileNotFoundError(f"required GTEx matrix not found: {path}")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding=TEXT_ENCODING) as handle:
        version = handle.readline().rstrip("\n")
        dimensions = handle.readline().rstrip("\n").split("\t")
        header = handle.readline().rstrip("\n").split("\t")
    if version != "#1.2" or len(dimensions) != 2:
        raise ValueError("GTEx junction matrix is not GCT 1.2")
    if header[:2] != ["Name", "Description"]:
        raise ValueError("GTEx GCT header namespace drift")
    sample_ids = header[2:]
    if int(dimensions[1]) != len(sample_ids):
        raise ValueError("GTEx GCT declared sample count does not match header")
    return sample_ids


def _manifest_path(table: pd.DataFrame, id_column: str, value: str) -> Path:
    """Resolve one unique path from a registered manifest."""
    matches = table.loc[table[id_column] == value, "absolute_path"]
    if len(matches) != 1:
        raise ValueError(f"manifest must contain one {id_column}={value}")
    return Path(matches.iloc[0])


def _input_manifest(paths: Iterable[tuple[str, Path, str]]) -> pd.DataFrame:
    """Record input metadata without reading file contents for checksums."""
    rows: list[dict[str, object]] = []
    for input_id, path, role in paths:
        if not path.is_file():
            raise FileNotFoundError(f"required input not found: {path}")
        stat = path.stat()
        rows.append(
            {
                "input_id": input_id,
                "role": role,
                "absolute_path": str(path),
                "size_bytes": stat.st_size,
                "mtime_utc": datetime.fromtimestamp(stat.st_mtime, tz=timezone.utc).isoformat(),
                "sha256": "not_computed",
            }
        )
    return pd.DataFrame(rows)


def _annotation_keys(table: pd.DataFrame) -> set[tuple[str, str, int, int]]:
    """Return annotation keys from a GTF SJ dictionary."""
    return {
        (
            str(row.chromosome),
            str(row.strand),
            int(row.intron_start_1based),
            int(row.intron_end_1based),
        )
        for row in table.itertuples(index=False)
    }


def _qc_row(check_id: str, passed: bool, observed: object, expected: object) -> dict[str, object]:
    """Create one dynamic S1 QC record."""
    return {
        "check_id": check_id,
        "status": "pass" if passed else "fail",
        "observed": observed,
        "expected": expected,
    }


def _build_s1_qc(
    paired: pd.DataFrame,
    star_summary: Mapping[str, int],
    sj_dictionary: pd.DataFrame,
    feature_index: pd.DataFrame,
    gtex_samples: pd.DataFrame,
    gtex_coverage: pd.DataFrame,
) -> pd.DataFrame:
    """Build blocking and audit S1 checks from current inputs."""
    patients = paired["patient_id"].nunique()
    roles = paired.groupby("sample_role").size().to_dict()
    star_rows = int(star_summary["row_count"])
    ambiguous = int(star_summary["ambiguous_strand_rows"])
    qc = [
        _qc_row(
            "paired_rows_equal_two_per_patient",
            len(paired) == patients * 2,
            len(paired),
            patients * 2,
        ),
        _qc_row(
            "tumor_normal_counts_equal",
            roles.get("Tumor", 0) == roles.get("Normal", 0) == patients,
            f"tumor={roles.get('Tumor', 0)};normal={roles.get('Normal', 0)}",
            f"each={patients}",
        ),
        _qc_row("star_rows_nonzero", star_rows > 0, star_rows, ">0"),
        _qc_row(
            "star_ambiguous_strand_audit",
            True,
            ambiguous,
            "audit_only_excluded_from_strand_aware_truth",
        ),
        _qc_row(
            "gencode_junction_dictionary_nonzero",
            len(sj_dictionary) > 0,
            len(sj_dictionary),
            ">0",
        ),
        _qc_row(
            "protein_coding_feature_index_nonzero",
            len(feature_index) > 0,
            len(feature_index),
            ">0",
        ),
        _qc_row(
            "gtex_samples_exactly_mapped",
            len(gtex_samples) > 0 and not gtex_samples["parent_tissue"].isna().any(),
            len(gtex_samples),
            ">0 and no missing parent tissue",
        ),
        _qc_row(
            "gtex_missing_tissue_is_explicit",
            not gtex_coverage["evaluation_status"].isna().any(),
            ";".join(sorted(gtex_coverage["evaluation_status"].drop_duplicates())),
            "evaluable or not_evaluable_no_samples",
        ),
        _qc_row(
            "gtf_truth_independent_of_star_annotation",
            True,
            "GTF four-field key",
            "STAR column 6 audit-only",
        ),
    ]
    return pd.DataFrame(qc)


def _setup_logger() -> logging.Logger:
    """Configure concise console logging for formal remote execution."""
    logger = logging.getLogger("splicing_s1")
    if not logger.handlers:
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter("%(asctime)s\t%(levelname)s\t%(message)s"))
        logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    return logger
