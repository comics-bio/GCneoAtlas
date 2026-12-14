#!/usr/bin/env python3
# Biological logic | Annotated splice junctions | S1 Event and transcript interpretation
# Distribute native carrier transcript tasks across workers and merge them in the
# specified order.
# A junction carried by several ENSTs must retain all corresponding segment maps.
# Empty or failed shards cannot be interpreted as evidence against a transcript.

"""04: Deterministic S1 process shards and DuckDB canonical merge."""

from __future__ import annotations

import csv
import re
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path
from typing import Callable, Iterable, Mapping, Sequence

import pandas as pd

TASK_ID_COLUMN = "reconstruction_task_id"
WORKER_ID_COLUMN = "worker_id"

# ======================== PARAMETERS ========================
MEMORY_LIMIT_PATTERN = re.compile(r"^[1-9][0-9]*(?:MB|GB)$")
CSV_FIELD_SIZE_LIMIT = 1_000_000_000
TASK_FLUSH_SIZE = 32
# ============================================================


def assign_round_robin_shards(
    tasks: pd.DataFrame,
    worker_count: int,
    max_workers: int,
) -> pd.DataFrame:
    """Stable-sort reconstruction tasks and assign deterministic worker IDs."""
    workers = int(worker_count)
    maximum = int(max_workers)
    if not 1 <= workers <= maximum:
        raise ValueError(f"worker_count must be between 1 and {maximum}")
    if TASK_ID_COLUMN not in tasks.columns:
        raise ValueError(f"tasks missing required column: {TASK_ID_COLUMN}")
    task_ids = tasks[TASK_ID_COLUMN].astype(str)
    if (task_ids.str.strip() == "").any() or task_ids.duplicated().any():
        raise ValueError("reconstruction task IDs must be unique and nonblank")
    ordered = tasks.assign(**{TASK_ID_COLUMN: task_ids}).sort_values(
        TASK_ID_COLUMN,
        kind="stable",
    )
    ordered = ordered.reset_index(drop=True)
    ordered[WORKER_ID_COLUMN] = [index % workers for index in range(len(ordered))]
    return ordered


def append_tsv_shard(
    table: pd.DataFrame,
    output_path: Path,
    columns: Sequence[str],
) -> None:
    """Append one task table to a schema-stable worker-local TSV shard."""
    expected = list(columns)
    if list(table.columns) != expected:
        raise ValueError(
            f"TSV shard schema mismatch: expected={expected};observed={list(table.columns)}"
        )
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    write_header = not path.exists()
    table.to_csv(
        path,
        sep="\t",
        index=False,
        mode="a",
        header=write_header,
        lineterminator="\n",
    )


def process_task_shard(
    worker_id: int,
    tasks: Iterable[Mapping[str, object]],
    shard_root: Path,
    output_schemas: Mapping[str, Sequence[str]],
    task_processor: Callable[[Mapping[str, object], object], Mapping[str, pd.DataFrame]],
    fasta_factory: Callable[[], object],
) -> dict[str, object]:
    """Process tasks serially with one worker-owned FASTA context and TSV shards."""
    worker_root = Path(shard_root) / f"worker_{int(worker_id):03d}"
    worker_root.mkdir(parents=True, exist_ok=True)
    output_paths = {output_id: worker_root / f"{output_id}.tsv" for output_id in output_schemas}
    for output_id, columns in output_schemas.items():
        append_tsv_shard(
            pd.DataFrame(columns=list(columns)),
            output_paths[output_id],
            columns,
        )

    row_counts = {output_id: 0 for output_id in output_schemas}
    pending = {output_id: [] for output_id in output_schemas}
    task_count = 0
    with fasta_factory() as fasta:
        fasta_backend = str(getattr(fasta, "backend", type(fasta).__name__))
        for task in tasks:
            task_count += 1
            outputs = task_processor(task, fasta)
            if set(outputs) != set(output_schemas):
                raise ValueError(
                    "task processor output mismatch: "
                    f"expected={sorted(output_schemas)};"
                    f"observed={sorted(outputs)}"
                )
            for output_id, columns in output_schemas.items():
                table = outputs[output_id]
                row_counts[output_id] += len(table)
                if not table.empty:
                    pending[output_id].append(table)
            if task_count % TASK_FLUSH_SIZE == 0:
                for output_id, columns in output_schemas.items():
                    if pending[output_id]:
                        append_tsv_shard(
                            pd.concat(pending[output_id], ignore_index=True),
                            output_paths[output_id],
                            columns,
                        )
                        pending[output_id].clear()

        for output_id, columns in output_schemas.items():
            if pending[output_id]:
                append_tsv_shard(
                    pd.concat(pending[output_id], ignore_index=True),
                    output_paths[output_id],
                    columns,
                )

    return {
        "worker_id": int(worker_id),
        "status": "success",
        "task_count": task_count,
        "fasta_backend": fasta_backend,
        "row_counts": row_counts,
    }


def run_worker_pool(
    jobs: Sequence[object],
    worker_function: Callable[[object], Mapping[str, object]],
    done_marker: Path,
    max_workers: int,
    executor_class=ProcessPoolExecutor,
    progress=None,
    progress_interval_seconds: float = 30,
) -> list[dict[str, object]]:
    """Run worker jobs and keep the stage marker absent after any failure."""
    marker = Path(done_marker)
    if marker.exists():
        marker.unlink()
    if not jobs:
        raise ValueError("worker pool requires at least one job")
    workers = int(max_workers)
    if workers < 1:
        raise ValueError("max_workers must be positive")
    results: list[dict[str, object]] = []
    try:
        with executor_class(max_workers=min(workers, len(jobs))) as executor:
            futures = [executor.submit(worker_function, job) for job in jobs]
            pending = set(futures)
            while pending:
                completed, pending = wait(
                    pending, timeout=progress_interval_seconds, return_when=FIRST_COMPLETED
                )
                if not completed and progress:
                    progress(
                        f"RUNNING projection workers_complete={len(results)}/{len(jobs)} "
                        f"workers_pending={len(pending)}"
                    )
                for future in completed:
                    result = dict(future.result())
                    if result.get("status") != "success":
                        raise RuntimeError(
                            f"worker returned non-success status: {result.get('worker_id')}"
                        )
                    results.append(result)
                    if progress:
                        progress(
                            f"COMPUTED worker={result['worker_id']} "
                            f"tasks={result.get('task_count', 0)} "
                            f"workers_complete={len(results)}/{len(jobs)} "
                            f"rows={result.get('row_counts', {})}"
                        )
    except Exception as error:
        if marker.exists():
            marker.unlink()
        raise RuntimeError("worker pool failed") from error
    return sorted(results, key=lambda result: int(result["worker_id"]))


def verify_worker_shard_results(
    worker_results: Sequence[Mapping[str, object]],
    shard_root: Path,
    output_schemas: Mapping[str, Sequence[str]],
    expected_worker_count: int,
) -> None:
    """Reverify every worker shard before canonical merge."""
    expected_count = int(expected_worker_count)
    worker_ids = [int(result["worker_id"]) for result in worker_results]
    if worker_ids != list(range(expected_count)):
        raise ValueError(
            "worker result IDs are incomplete or out of order: "
            f"expected={list(range(expected_count))};observed={worker_ids}"
        )
    expected_outputs = set(output_schemas)
    for result in worker_results:
        worker_id = int(result["worker_id"])
        if str(result.get("status")) != "success" or int(result["task_count"]) < 1:
            raise ValueError(f"worker result is incomplete: worker_id={worker_id}")
        row_counts = dict(result["row_counts"])
        if set(row_counts) != expected_outputs:
            raise ValueError(f"worker output registry mismatch: worker_id={worker_id}")
        worker_root = Path(shard_root) / f"worker_{worker_id:03d}"
        for output_id, columns in output_schemas.items():
            path = worker_root / f"{output_id}.tsv"
            if not path.is_file():
                raise FileNotFoundError(f"worker shard missing: {path}")
            previous_field_limit = csv.field_size_limit()
            try:
                # Long intronic projections can exceed csv's 128 KiB default.
                csv.field_size_limit(CSV_FIELD_SIZE_LIMIT)
                with path.open("r", encoding="utf-8", newline="") as handle:
                    reader = csv.reader(handle, delimiter="\t")
                    header = next(reader, [])
                    observed_rows = sum(1 for _ in reader)
            finally:
                csv.field_size_limit(previous_field_limit)
            if header != list(columns):
                raise ValueError(
                    f"worker shard schema mismatch: worker_id={worker_id};output_id={output_id}"
                )
            if observed_rows != int(row_counts[output_id]):
                raise ValueError(
                    f"worker shard row-count mismatch: worker_id={worker_id};"
                    f"output_id={output_id};expected={row_counts[output_id]};"
                    f"observed={observed_rows}"
                )


def _validated_connection(memory_limit: str, threads: int):
    """Open an in-memory DuckDB connection with bounded resources."""
    try:
        import duckdb
    except ImportError as error:
        raise RuntimeError(
            "DuckDB is required for disk-streaming execution; install the "
            "registered project environment before running this path"
        ) from error
    if not MEMORY_LIMIT_PATTERN.fullmatch(str(memory_limit)):
        raise ValueError("DuckDB memory_limit must use integer MB or GB units")
    thread_count = int(threads)
    if thread_count < 1:
        raise ValueError("DuckDB threads must be positive")
    connection = duckdb.connect(database=":memory:")
    connection.execute(f"SET memory_limit = '{memory_limit}'")
    connection.execute(f"SET threads = {thread_count}")
    return connection


def _quote_identifier(value: str) -> str:
    """Quote one validated DuckDB identifier."""
    return '"' + str(value).replace('"', '""') + '"'


def _sql_path(path: Path) -> str:
    """Return one escaped DuckDB string literal for a local path."""
    return "'" + Path(path).resolve().as_posix().replace("'", "''") + "'"


def _copy_query(connection, query: str, output_path: Path) -> None:
    """COPY one canonical query atomically to a UTF-8 LF TSV."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    if temporary.exists():
        temporary.unlink()
    try:
        connection.execute(
            f"COPY ({query}) TO {_sql_path(temporary)} "
            "(FORMAT CSV, HEADER TRUE, DELIMITER '\t', QUOTE '\"', "
            "ESCAPE '\"', NULL '')"
        )
        temporary.replace(path)
    finally:
        if temporary.exists():
            temporary.unlink()


def merge_tsv_shards(
    shard_paths: Sequence[Path],
    output_path: Path,
    columns: Sequence[str],
    order_by: Sequence[str],
    numeric_order_columns: Sequence[str],
    memory_limit: str,
    threads: int,
) -> dict[str, object]:
    """Merge worker TSV shards with all-varchar parsing and canonical ordering."""
    paths = [Path(path) for path in shard_paths]
    if not paths or any(not path.is_file() for path in paths):
        raise FileNotFoundError("all required TSV shards must exist before merge")
    expected = list(columns)
    for path in paths:
        with path.open("r", encoding="utf-8") as handle:
            header = handle.readline().rstrip("\r\n").split("\t")
        if header != expected:
            raise ValueError(
                f"TSV shard header mismatch for {path}: expected={expected};observed={header}"
            )
    unknown_order = set(order_by) - set(expected)
    unknown_numeric = set(numeric_order_columns) - set(order_by)
    if unknown_order or unknown_numeric:
        raise ValueError("canonical order columns must belong to the output schema")

    connection = _validated_connection(memory_limit, threads)
    try:
        path_list = ",".join(_sql_path(path) for path in paths)
        connection.execute(
            "CREATE VIEW shard_rows AS SELECT * FROM read_csv("
            f"[{path_list}], delim='\\t', header=true, all_varchar=true, "
            "null_padding=false)"
        )
        observed = [row[0] for row in connection.execute("DESCRIBE shard_rows").fetchall()]
        if observed != expected:
            raise ValueError(
                f"DuckDB shard schema mismatch: expected={expected};observed={observed}"
            )
        select_columns = ", ".join(_quote_identifier(column) for column in expected)
        numeric = set(numeric_order_columns)
        order_terms = []
        for column in order_by:
            identifier = _quote_identifier(column)
            if column in numeric:
                order_terms.extend([f"TRY_CAST({identifier} AS HUGEINT)", identifier])
            else:
                order_terms.append(identifier)
        query = f"SELECT {select_columns} FROM shard_rows"
        if order_terms:
            query += " ORDER BY " + ", ".join(order_terms)
        _copy_query(connection, query, output_path)
        row_count = int(connection.execute("SELECT COUNT(*) FROM shard_rows").fetchone()[0])
    finally:
        connection.close()
    return {
        "row_count": row_count,
    }
