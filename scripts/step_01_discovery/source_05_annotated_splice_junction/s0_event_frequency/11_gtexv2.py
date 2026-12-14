# Biological logic | Annotated splice junctions | S0 Event frequency
# Exclude the target junction from its annotated reference candidates.
# Use the sample's maximum eligible reference count when computing usage.
# Require ≥2 unique reads, depth ≥10 and usage rounded to four decimals ≥1%.
# Exclude at ≥1% positive SAMPIDs among all registered SAMPIDs in any non-Testis
# parent tissue, including stomach.

"""11: GTEx v2 UNIQUE sample-maximum reference calling and tissue-specific PSR."""

from __future__ import annotations

import gzip
import json
import time
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib import import_module
from pathlib import Path
from urllib.parse import urlparse

import numpy as np
import pandas as pd
from scipy.io import mminfo

# =============================================================================
# Parameters
# =============================================================================
_normal = import_module("05_event_frequency")
_resume = import_module("10_resume")
_io = import_module("01_io")
MIN_READS = _normal.GTEX_MIN_READS
MIN_DEPTH = _normal.GTEX_MIN_DEPTH
MIN_USAGE = _normal.GTEX_MIN_USAGE
USAGE_DECIMALS = _normal.USAGE_DECIMALS
PSR_DENOMINATOR = 100
IGNORED_TISSUES = frozenset({"Testis"})
READ_CHUNK_ROWS = 500_000
MAX_GTEX_WORKERS = 4
GTEX_MEMORY_BUDGET_GB = 32
WRITE_FULL_RECORD_CALLS = False
COORDINATES = ["chromosome", "strand", "start", "end"]
SAMPLE_COLUMNS = [
    "rail_id",
    "recount_project",
    "SAMPID",
    "SUBJID",
    "parent_tissue",
    "source_tissue",
]


def load_sample_scope(path: Path) -> pd.DataFrame:
    """Use the audited gtexv2 primary-tissue manifest, not GTEx v11 GCT headers."""
    samples = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    required = set(SAMPLE_COLUMNS)
    if not required.issubset(samples.columns):
        raise ValueError(f"GTEx v2 sample scope missing {sorted(required - set(samples.columns))}")
    if samples.empty or samples.rail_id.duplicated().any():
        raise ValueError("GTEx v2 scope must have unique processing-record rail_id")
    if samples[SAMPLE_COLUMNS].eq("").any().any():
        raise ValueError("GTEx v2 scope has missing sample identity")
    if (
        "tissue_class" not in samples
        or not samples.tissue_class.eq("annotated_primary_tissue").all()
    ):
        raise ValueError("GTEx v2 scope must contain audited primary tissues only")
    for column in ["parent_tissue", "SUBJID"]:
        if samples.groupby("SAMPID")[column].nunique().gt(1).any():
            raise ValueError(f"GTEx SAMPID has inconsistent {column}")
    samples["sample_id"] = samples.SAMPID
    samples["action"] = np.where(
        samples.parent_tissue.isin(IGNORED_TISSUES), "flag_only", "exclude"
    )
    samples["flag_field"] = np.where(
        samples.parent_tissue.eq("Testis"), "immune_privileged_expression_flag", "none"
    )
    return samples


def sample_tissue_manifest(samples: pd.DataFrame) -> pd.DataFrame:
    """One biological SAMPID, with processing-record provenance retained separately."""
    columns = ["sample_id", "parent_tissue", "source_tissue", "SUBJID", "action", "flag_field"]
    if samples.groupby("sample_id").source_tissue.nunique().gt(1).any():
        raise ValueError("GTEx SAMPID has conflicting source tissues")
    return samples[columns].drop_duplicates().reset_index(drop=True)


def validate_tissue_policy(policy: pd.DataFrame, samples: pd.DataFrame) -> None:
    """Reject stale count-based policies or changes to the registered tissue grouping."""
    required = {"source_tissue", "parent_tissue", "action", "positive_sample_rate_to_exclude"}
    if not required.issubset(policy.columns) or policy.source_tissue.duplicated().any():
        raise ValueError("Invalid GTEx v2 PSR tissue policy")
    if (
        not pd.to_numeric(policy.positive_sample_rate_to_exclude, errors="raise")
        .eq(1 / PSR_DENOMINATOR)
        .all()
    ):
        raise ValueError("GTEx tissue policy must use PSR >= 1%")
    expected = np.where(policy.parent_tissue.isin(IGNORED_TISSUES), "flag_only", "exclude")
    if not policy.action.eq(expected).all():
        raise ValueError("GTEx policy must ignore only Testis; Stomach participates")
    observed = samples[["source_tissue", "parent_tissue"]].drop_duplicates()
    joined = observed.merge(
        policy[list(required)],
        on=["source_tissue", "parent_tissue"],
        how="left",
        validate="one_to_one",
    )
    if joined.action.isna().any():
        raise ValueError("GTEx sample scope has unmatched tissue policy/grouping")


def unique_input_paths(
    manifest_path: Path, raw_root: Path, samples: pd.DataFrame
) -> dict[str, Path]:
    """Resolve already downloaded complete UNIQUE inputs; never start a download."""
    manifest = pd.read_csv(manifest_path, sep="\t", dtype=str, keep_default_na=False)
    required = {"project", "file_source", "unique_MM_url", "unique_RR_url", "unique_ID_url"}
    if not required.issubset(manifest.columns) or manifest.project.duplicated().any():
        raise ValueError("Invalid recount3 GTEx UNIQUE download manifest")
    projects = set(samples.recount_project)
    selected = manifest.loc[manifest.project.isin(projects)]
    if set(selected.project) != projects or not selected.file_source.eq("gtex").all():
        raise ValueError("Sample scope is not closed against the GTEx project manifest")
    paths = {}
    for row in selected.itertuples(index=False):
        for extension in ["MM", "RR", "ID"]:
            filename = Path(urlparse(getattr(row, f"unique_{extension}_url")).path).name
            if not filename.endswith(f".UNIQUE.{extension}.gz"):
                raise ValueError("GTEx calling requires UNIQUE counts, not Snaptron ALL coverage")
            path = Path(raw_root) / filename
            if not path.is_file() or path.stat().st_size == 0:
                raise FileNotFoundError(f"Complete GTEx UNIQUE input required: {path}")
            paths[f"gtexv2_{row.project}_{extension}"] = path
    return paths


def build_query(
    lineages: pd.DataFrame, dictionary: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """All same-strand annotated introns overlapping each target; no shared-boundary gate."""
    annotated = (
        dictionary[["chromosome", "strand", "intron_start_1based", "intron_end_1based"]]
        .drop_duplicates()
        .rename(columns={"intron_start_1based": "start", "intron_end_1based": "end"})
    )
    annotated["start"] = pd.to_numeric(annotated.start, errors="raise").astype("int64")
    annotated["end"] = pd.to_numeric(annotated.end, errors="raise").astype("int64")
    annotated["junction_id"] = (
        "SJ_"
        + annotated.chromosome
        + "_"
        + annotated.start.astype(str)
        + "_"
        + annotated.end.astype(str)
        + "_"
        + annotated.strand.map({"+": "plus", "-": "minus"})
    )
    relations = []
    targets = (
        lineages[
            ["junction_id", "chromosome", "strand", "intron_start_1based", "intron_end_1based"]
        ]
        .drop_duplicates()
        .rename(columns={"intron_start_1based": "start", "intron_end_1based": "end"})
    )
    for row in lineages.itertuples(index=False):
        # SSNIP compares 1-based intron coordinates strictly; endpoint-only contact is excluded.
        matching = annotated.loc[
            annotated.chromosome.eq(row.chromosome)
            & annotated.strand.eq(row.strand)
            & annotated.start.lt(row.intron_end_1based)
            & annotated.end.gt(row.intron_start_1based)
            & annotated.junction_id.ne(row.junction_id)
        ].copy()
        matching["neo_sj_gene_lineage_id"] = row.neo_sj_gene_lineage_id
        relations.append(matching)
    relation = (
        pd.concat(relations, ignore_index=True)
        if relations
        else pd.DataFrame(columns=list(annotated) + ["neo_sj_gene_lineage_id"])
    )
    query = pd.concat([targets, relation[targets.columns]], ignore_index=True).drop_duplicates(
        "junction_id"
    )
    query = query.sort_values("junction_id").reset_index(drop=True)
    query["query_index"] = np.arange(len(query))
    if query.duplicated(COORDINATES).any():
        raise ValueError("Duplicate physical junction coordinates in GTEx query")
    return query, relation


def extract_project(
    paths: dict[str, Path], project: str, query: pd.DataFrame, samples: pd.DataFrame
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Stream a complete validated Matrix Market matrix, keeping only queried rows."""
    matrix_path = paths[f"gtexv2_{project}_MM"]
    with gzip.open(matrix_path, "rb") as handle:
        rows, columns, entries, matrix_format, field, symmetry = mminfo(handle)
    if (matrix_format, field, symmetry) != ("coordinate", "integer", "general"):
        raise ValueError("GTEx UNIQUE matrix must be coordinate integer general")
    ids = pd.read_csv(paths[f"gtexv2_{project}_ID"], sep="\t", dtype=str)
    if list(ids) != ["rail_id"] or len(ids) != columns or not ids.rail_id.is_unique:
        raise ValueError("GTEx matrix/ID dimensions or sample keys differ")
    expected = samples.loc[samples.recount_project.eq(project), "rail_id"]
    if not set(expected).issubset(set(ids.rail_id)):
        raise ValueError("GTEx project matrix is missing registered processing records")
    selected = ids.rail_id.isin(expected).to_numpy()
    selected_ids = ids.loc[selected, "rail_id"].to_numpy(dtype=str)
    column_map = np.full(columns, -1, dtype=np.int64)
    column_map[selected] = np.arange(selected.sum())
    row_map = np.full(rows, -1, dtype=np.int64)
    presence = np.zeros(len(query), dtype=bool)
    offset = 0
    for rr in pd.read_csv(
        paths[f"gtexv2_{project}_RR"], sep="\t", usecols=COORDINATES, chunksize=READ_CHUNK_ROWS
    ):
        rr["matrix_row0"] = np.arange(offset, offset + len(rr))
        offset += len(rr)
        matching = rr.merge(query, on=COORDINATES, how="inner", validate="many_to_one")
        if matching.query_index.duplicated().any() or presence[matching.query_index].any():
            raise ValueError("GTEx RR contains duplicate queried junctions")
        row_map[matching.matrix_row0] = matching.query_index
        presence[matching.query_index] = True
    if offset != rows:
        raise ValueError("GTEx RR row count differs from matrix dimensions")
    counts = np.zeros((len(query), len(selected_ids)), dtype=np.int64)
    seen = np.zeros(counts.shape, dtype=bool)
    observed_entries = 0
    with gzip.open(matrix_path, "rt") as handle:
        line = handle.readline()
        while line.startswith("%"):
            line = handle.readline()
        for chunk in pd.read_csv(
            handle,
            sep=r"\s+",
            header=None,
            names=["row", "column", "count"],
            dtype=np.int64,
            chunksize=READ_CHUNK_ROWS,
        ):
            observed_entries += len(chunk)
            if not (
                chunk.row.between(1, rows).all()
                and chunk.column.between(1, columns).all()
                and chunk["count"].ge(0).all()
            ):
                raise ValueError("Invalid GTEx sparse matrix coordinate/count")
            qi = row_map[chunk.row.to_numpy() - 1]
            ci = column_map[chunk.column.to_numpy() - 1]
            keep = (qi >= 0) & (ci >= 0)
            qi, ci = qi[keep], ci[keep]
            if seen[qi, ci].any() or len(np.unique(qi * len(selected_ids) + ci)) != len(qi):
                raise ValueError("Duplicate GTEx matrix query cell")
            counts[qi, ci] = chunk.loc[keep, "count"].to_numpy()
            seen[qi, ci] = True
    if observed_entries != entries:
        raise ValueError("GTEx sparse matrix entry count incomplete")
    # Zero is a completed raw-catalogue non-detection, not a missing curated GCT row.
    # Presence is returned explicitly and retained in the project coverage audit.
    return counts, selected_ids, presence


def extract_and_store_project(
    paths: dict[str, Path],
    project: str,
    query: pd.DataFrame,
    samples: pd.DataFrame,
    work_root: Path,
    legacy_root: Path | None = None,
) -> dict[str, object]:
    """One process owns one independent project and returns compact integer summaries."""
    started = time.perf_counter()
    destination = work_root / f"{project}.npz"
    marker = work_root / f"{project}.complete.json"
    inputs = _resume.file_metadata(
        {key: value for key, value in paths.items() if key.startswith(f"gtexv2_{project}_")}
    )
    candidate = None
    reason = "project_checkpoint_absent"
    if marker.is_file() and destination.is_file():
        saved = json.loads(marker.read_text(encoding="utf-8"))
        if (
            saved.get("inputs") == inputs
            and saved.get("output") == _resume.file_metadata({"counts": destination})["counts"]
        ):
            candidate = destination
            reason = "same_complete_UNIQUE_inputs"
        else:
            reason = "project_inputs_or_output_changed"
    elif legacy_root is not None and (Path(legacy_root) / f"{project}.npz").is_file():
        # The runner admits this root only after checking prior .done and raw-input provenance.
        candidate = Path(legacy_root) / f"{project}.npz"
        reason = "validated_prior_run_UNIQUE_counts"
    reused = False
    query_ids = query.junction_id.to_numpy(dtype=str)
    if candidate is not None:
        with np.load(candidate) as stored:
            cached_ids = (
                stored["query_junction_ids"]
                if "query_junction_ids" in stored
                else pd.read_csv(
                    candidate.parent / "gtexv2_query.tsv", sep="\t", usecols=["junction_id"]
                ).junction_id.to_numpy(dtype=str)
            )
            positions = pd.Index(cached_ids).get_indexer(query_ids)
            ids = stored["rail_ids"]
            if (positions >= 0).all() and set(ids) == set(samples.rail_id):
                counts, presence = stored["counts"][positions], stored["presence"][positions]
                reused = True
            else:
                reason = "additional_query_junctions_or_processing_records_required"
    if not reused:
        marker.unlink(missing_ok=True)
        counts, ids, presence = extract_project(paths, project, query, samples)
    if not reused or candidate != destination or not np.array_equal(cached_ids, query_ids):
        np.savez_compressed(
            destination,
            counts=counts,
            rail_ids=ids,
            presence=presence,
            query_junction_ids=query_ids,
        )
    _io.write_json_atomic(
        {
            "inputs": inputs,
            "output": _resume.file_metadata({"counts": destination})["counts"],
            "query_rows": len(query),
            "n_records": len(ids),
            "catalogue_validation": "complete_UNIQUE_MM_RR_ID",
        },
        marker,
    )
    print(
        json.dumps(
            {
                "phase": "gtex_UNIQUE_extract",
                "project": project,
                "action": "REUSE" if reused else "COMPUTE",
                "reason": reason,
                "path": str(destination),
                "query_rows": len(query),
                "records": len(ids),
                "bytes": destination.stat().st_size,
            }
        ),
        flush=True,
    )
    return {
        "project": project,
        "presence": presence,
        "seconds": time.perf_counter() - started,
        "n_records": len(ids),
        "counts_reused": reused,
    }


def compute_gtex_stage(
    manifest_path: Path,
    raw_root: Path,
    sample_scope: pd.DataFrame,
    lineages: pd.DataFrame,
    recurrent: pd.DataFrame,
    dictionary: pd.DataFrame,
    work_root: Path,
    threads: int = 1,
    legacy_root: Path | None = None,
) -> dict[str, pd.DataFrame]:
    """Select each GTEx record's highest-read reference, then assess each tissue."""
    selected_lineages = lineages.loc[
        lineages.neo_sj_gene_lineage_id.isin(
            recurrent.loc[recurrent.recurrent, "neo_sj_gene_lineage_id"]
        )
    ].copy()
    paths = unique_input_paths(manifest_path, raw_root, sample_scope)
    query, relation = build_query(selected_lineages, dictionary)
    work_root = Path(work_root)
    work_root.mkdir(parents=True, exist_ok=True)
    _io.write_tsv_atomic(query, work_root / "gtexv2_query.tsv")
    index = query.set_index("junction_id").query_index
    coverage = []
    samples_by_id = sample_scope.set_index("rail_id", drop=False)
    projects = sorted(sample_scope.recount_project.unique())
    if not 1 <= int(threads) <= 40:
        raise ValueError("GTEx CPU budget must be within 1-40")
    # Dense query counts + boolean duplicate map + streamed pandas chunks.
    # This is a conservative scheduling estimate, not a substitute for measured RSS.
    project_estimates = []
    for project in projects:
        with gzip.open(paths[f"gtexv2_{project}_MM"], "rb") as handle:
            matrix_rows, matrix_columns, *_ = mminfo(handle)
        n_records = int(sample_scope.recount_project.eq(project).sum())
        project_estimates.append(
            len(query) * n_records * 18
            + matrix_rows * 8
            + matrix_columns * 160
            + READ_CHUNK_ROWS * 160
        )
    estimated_worker_bytes = max(512 * 1024**2, max(project_estimates))
    memory_workers = int(GTEX_MEMORY_BUDGET_GB * 1024**3 // estimated_worker_bytes)
    if memory_workers < 1:
        raise MemoryError(
            "One GTEx project exceeds the configured memory estimate; increase GTEX_MEMORY_BUDGET_GB after resource review"
        )
    workers = min(int(threads), MAX_GTEX_WORKERS, len(projects), memory_workers)
    summaries = []
    if workers == 1:
        for project in projects:
            summaries.append(
                extract_and_store_project(
                    paths,
                    project,
                    query,
                    sample_scope.loc[sample_scope.recount_project.eq(project)],
                    work_root,
                    legacy_root,
                )
            )
    else:
        with ProcessPoolExecutor(
            max_workers=workers, mp_context=multiprocessing.get_context("spawn")
        ) as pool:
            pending = {
                pool.submit(
                    extract_and_store_project,
                    paths,
                    project,
                    query,
                    sample_scope.loc[sample_scope.recount_project.eq(project)],
                    work_root,
                    legacy_root,
                ): project
                for project in projects
            }
            for completed in as_completed(pending):
                summary = completed.result()
                summaries.append(summary)
                print(
                    json.dumps(
                        {
                            "phase": "gtex_UNIQUE_extract",
                            "project": summary["project"],
                            "action": "REUSE" if summary["counts_reused"] else "OUTPUT_COMPLETE",
                            "records": summary["n_records"],
                            "query_rows": len(query),
                            "seconds": summary["seconds"],
                            "path": str(work_root / f"{summary['project']}.npz"),
                        }
                    ),
                    flush=True,
                )
    for summary in sorted(summaries, key=lambda x: x["project"]):
        coverage.append(
            pd.DataFrame(
                {
                    "project": summary["project"],
                    "junction_id": query.junction_id,
                    "row_present": summary["presence"],
                    "query_status": np.where(
                        summary["presence"],
                        "listed_in_complete_raw_catalogue",
                        "queried_not_detected_in_complete_raw_catalogue",
                    ),
                }
            )
        )
    (work_root / "parallel_metadata.json").write_text(
        json.dumps(
            {
                "requested_cores": int(threads),
                "project_workers": workers,
                "memory_budget_gb": GTEX_MEMORY_BUDGET_GB,
                "estimated_worker_bytes": estimated_worker_bytes,
                "projects": [{k: v for k, v in x.items() if k != "presence"} for x in summaries],
                "reference_selection": "per_processing_record_max_unique_reads_full_GTF_overlap",
                "full_zero_record_table_written": WRITE_FULL_RECORD_CALLS,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "action": "OUTPUT_WRITTEN",
                "path": str(work_root / "parallel_metadata.json"),
                "projects": len(projects),
                "workers": workers,
            }
        ),
        flush=True,
    )
    # The candidate set is fixed by GTF, without TPM or cohort-read filtering.
    # Coordinate ordering makes equal-read selections deterministic across samples.
    relation = relation.sort_values(["neo_sj_gene_lineage_id", "start", "end", "junction_id"])
    reference_indices = {
        key: index.loc[group.junction_id].to_numpy(dtype=np.int64)
        for key, group in relation.groupby("neo_sj_gene_lineage_id", sort=False)
    }
    query_ids = query.junction_id.to_numpy()
    # Compact boolean matrices deduplicate biological samples across projects.
    # Full event x run text frames would consume much more memory and time.
    sample_meta = (
        sample_scope[["SAMPID", "parent_tissue"]]
        .drop_duplicates()
        .sort_values("SAMPID")
        .reset_index(drop=True)
    )
    sample_index = pd.Series(np.arange(len(sample_meta)), index=sample_meta.SAMPID)
    positive_matrix = np.zeros((len(selected_lineages), len(sample_meta)), dtype=bool)
    depth_matrix = np.zeros_like(positive_matrix)
    positive_frames = []
    call_columns = [
        "neo_sj_gene_lineage_id",
        "neo_sj_id",
        "junction_id",
        "rail_id",
        "sample_id",
        "parent_tissue",
        "unique_junction_reads",
        "primary_boundary_depth",
        "junction_usage_ratio",
        "gtex_positive",
        "depth_evaluable",
        "dominant_overlap_junction_id",
        "reference_unique_reads",
        "reference_candidate_count",
        "reference_status",
        "target_row_present",
        "usage_method",
    ]
    full_call_path = work_root / "gtexv2_record_calls.tsv.gz"
    if WRITE_FULL_RECORD_CALLS:
        pd.DataFrame(columns=call_columns).to_csv(
            full_call_path, sep="\t", index=False, compression="gzip"
        )
    for project in projects:
        with np.load(work_root / f"{project}.npz") as stored:
            counts, ids, presence = stored["counts"], stored["rail_ids"], stored["presence"]
            meta = samples_by_id.loc[ids]
            sample_codes = sample_index.loc[meta.SAMPID].to_numpy()
            for event_index, row in enumerate(selected_lineages.itertuples(index=False)):
                target_idx = int(index[row.junction_id])
                reads = counts[target_idx]
                candidate_indices = reference_indices.get(
                    row.neo_sj_gene_lineage_id, np.array([], dtype=np.int64)
                )
                if len(candidate_indices):
                    candidate_counts = counts[candidate_indices]
                    selected_indices = candidate_indices[candidate_counts.argmax(axis=0)]
                    ref_reads = counts[selected_indices, np.arange(len(ids))]
                    ref_ids = query_ids[selected_indices]
                    ref_status = np.where(
                        ref_reads > 0,
                        "annotated_overlap_supported",
                        "annotated_overlap_zero_support",
                    )
                else:
                    ref_reads = np.zeros(len(ids), dtype=np.int64)
                    ref_ids = np.full(len(ids), "not_applicable_no_annotated_overlap", dtype=object)
                    ref_status = np.full(len(ids), "no_annotated_overlap", dtype=object)
                depth = reads + ref_reads
                usage = np.round(
                    np.divide(reads, depth, out=np.zeros(len(ids)), where=depth > 0), USAGE_DECIMALS
                )
                positive = (reads >= MIN_READS) & (depth >= MIN_DEPTH) & (usage >= MIN_USAGE)
                np.logical_or.at(positive_matrix[event_index], sample_codes, positive)
                np.logical_or.at(depth_matrix[event_index], sample_codes, depth >= MIN_DEPTH)
                keep = np.ones(len(ids), dtype=bool) if WRITE_FULL_RECORD_CALLS else positive
                if not keep.any():
                    continue
                frame = pd.DataFrame(
                    {
                        "neo_sj_gene_lineage_id": row.neo_sj_gene_lineage_id,
                        "neo_sj_id": row.neo_sj_id,
                        "junction_id": row.junction_id,
                        "rail_id": ids[keep],
                        "sample_id": meta.SAMPID.to_numpy()[keep],
                        "parent_tissue": meta.parent_tissue.to_numpy()[keep],
                        "unique_junction_reads": reads[keep],
                        "primary_boundary_depth": depth[keep],
                        "junction_usage_ratio": usage[keep],
                        "gtex_positive": positive[keep],
                        "depth_evaluable": depth[keep] >= MIN_DEPTH,
                        "dominant_overlap_junction_id": ref_ids[keep],
                        "reference_unique_reads": ref_reads[keep],
                        "reference_candidate_count": len(candidate_indices),
                        "reference_status": ref_status[keep],
                        "target_row_present": bool(presence[target_idx]),
                        "usage_method": "sample_max_annotated_overlap",
                    }
                )
                if WRITE_FULL_RECORD_CALLS:
                    frame.to_csv(
                        full_call_path,
                        sep="\t",
                        index=False,
                        header=False,
                        mode="a",
                        compression="gzip",
                    )
                positive_frames.append(frame.loc[frame.gtex_positive])
    calls = (
        pd.concat(positive_frames, ignore_index=True)
        if positive_frames
        else pd.DataFrame(columns=call_columns)
    )
    _io.write_tsv_atomic(
        pd.concat(coverage, ignore_index=True), work_root / "gtexv2_project_row_coverage.tsv"
    )
    _io.write_tsv_atomic(relation, work_root / "gtexv2_reference_candidates.tsv")
    positive_samples = calls.sort_values(
        ["neo_sj_gene_lineage_id", "sample_id", "unique_junction_reads", "rail_id"],
        ascending=[True, True, False, True],
    ).drop_duplicates(["neo_sj_gene_lineage_id", "sample_id"])
    tissue_rows, risk_rows = [], []
    n_events = len(selected_lineages)
    excluded_matrix, no_depth_matrix = [], []
    for tissue, group in sample_meta.groupby("parent_tissue", sort=True):
        n_total = len(group)
        n_positive = positive_matrix[:, group.index].sum(axis=1)
        n_depth = depth_matrix[:, group.index].sum(axis=1)
        ignored = tissue in IGNORED_TISSUES
        excluded = (n_positive * PSR_DENOMINATOR >= n_total) & (not ignored)
        excluded_matrix.append(excluded)
        no_depth_matrix.append((n_depth == 0) & (not ignored))
        tissue_rows.append(
            pd.DataFrame(
                {
                    "neo_sj_gene_lineage_id": selected_lineages.neo_sj_gene_lineage_id.to_numpy(),
                    "parent_tissue": tissue,
                    "sample_count": n_total,
                    "positive_sample_count": n_positive,
                    "n_positive": n_positive,
                    "n_evaluable": n_total,
                    "frequency": n_positive / n_total,
                    "n_depth_evaluable_samples": n_depth,
                    "action": "flag_only" if ignored else "exclude",
                    "hard_exclusion": excluded,
                    "risk_status": np.where(
                        ignored,
                        "ignored_testis",
                        np.where(excluded, "hard_exclude", "below_PSR_threshold"),
                    ),
                    "evaluation_status": np.where(
                        n_depth == 0, "complete_raw_catalogue_no_depth", "complete_raw_catalogue"
                    ),
                    "positive_samples_to_exclude": (n_total + PSR_DENOMINATOR - 1)
                    // PSR_DENOMINATOR,
                    "flag_field": "immune_privileged_expression_flag" if ignored else "none",
                }
            )
        )
    any_excluded = (
        np.logical_or.reduce(excluded_matrix) if excluded_matrix else np.zeros(n_events, dtype=bool)
    )
    any_no_depth = (
        np.logical_or.reduce(no_depth_matrix) if no_depth_matrix else np.ones(n_events, dtype=bool)
    )
    for event_index, row in enumerate(selected_lineages.itertuples(index=False)):
        risk_rows.append(
            {
                "neo_sj_gene_lineage_id": row.neo_sj_gene_lineage_id,
                "hard_normal_tissue_exclusion": bool(any_excluded[event_index]),
                "target_organ_background_flag": bool(
                    positive_matrix[event_index, sample_meta.parent_tissue.eq("Stomach")].any()
                ),
                "immune_privileged_expression_flag": bool(
                    positive_matrix[event_index, sample_meta.parent_tissue.eq("Testis")].any()
                ),
                "any_parent_tissue_not_evaluable": bool(any_no_depth[event_index]),
                "retained_for_s3": not any_excluded[event_index],
            }
        )
    risk_columns = [
        "neo_sj_gene_lineage_id",
        "hard_normal_tissue_exclusion",
        "target_organ_background_flag",
        "immune_privileged_expression_flag",
        "any_parent_tissue_not_evaluable",
        "retained_for_s3",
    ]
    tissue_columns = [
        "neo_sj_gene_lineage_id",
        "parent_tissue",
        "sample_count",
        "positive_sample_count",
        "n_positive",
        "n_evaluable",
        "frequency",
        "n_depth_evaluable_samples",
        "action",
        "hard_exclusion",
        "risk_status",
        "evaluation_status",
        "positive_samples_to_exclude",
        "flag_field",
    ]
    return {
        "gtex_sample_positive": positive_samples.reset_index(drop=True),
        "gtex_tissue_risk": pd.concat(tissue_rows, ignore_index=True)
        if tissue_rows
        else pd.DataFrame(columns=tissue_columns),
        "recurrent_normal_retained": pd.DataFrame(risk_rows, columns=risk_columns),
    }
