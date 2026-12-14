# Biological logic | Annotated splice junctions | S1 Event and transcript interpretation
# Process each exact annotated junction–transcript pair and record the native
# projection and its segment provenance.
# Assign the exact annotated evidence tier to the matched junction.
# A lower-confidence coordinate projection cannot rescue a model lacking the target
# exon adjacency.

"""05: Formal Annotated_SJ S1 transcript-projection computation.

S1 stops at a reference-projected WT/MUT transcript hypothesis.  It does not
translate an ORF, predict RNA surveillance, or generate peptides; those are S2
and S3 responsibilities respectively.
"""

from __future__ import annotations

from importlib import import_module
from pathlib import Path
from typing import Callable, Mapping

import pandas as pd

io = import_module("01_io")
projection = import_module("02_projection")
data = import_module("03_projection_data")
parallel = import_module("04_parallel")

format_academic_neo_sj_label = io.format_academic_neo_sj_label
stable_id = io.stable_id
classify_kwok_topology = projection.classify_kwok_topology
reconstruct_transcript = projection.reconstruct_transcript
CANONICAL_CHROMOSOMES = data.CANONICAL_CHROMOSOMES
CANONICAL_CHROMOSOME_RULE = data.CANONICAL_CHROMOSOME_RULE
EVENT_TASK_COLUMNS = data.EVENT_TASK_COLUMNS
EXCLUSION_COLUMNS = data.EXCLUSION_COLUMNS
IndexedFastaFetcher = data.IndexedFastaFetcher
REFERENCE_PROJECTION_COLUMNS = data.REFERENCE_PROJECTION_COLUMNS
SEGMENT_PROVENANCE_COLUMNS = data.SEGMENT_PROVENANCE_COLUMNS
TOPOLOGY_COLUMNS = data.TOPOLOGY_COLUMNS
_base_context = data._base_context
_build_transcript_annotations = data._build_transcript_annotations
_compatible_transcript_annotations = data._compatible_transcript_annotations
_event_identity_key = data._event_identity_key
_exclusion_row = data._exclusion_row
_genomic_interval_trace = data._genomic_interval_trace
_index_annotations_by_identity = data._index_annotations_by_identity
_projection_failure_reason = data._projection_failure_reason
_reference_projection_row = data._reference_projection_row
_segment_provenance_rows = data._segment_provenance_rows
_technical_failure_detail = data._technical_failure_detail
_truthy = data._truthy
build_reconstruction_tasks = data.build_reconstruction_tasks
select_task_feature_index = data.select_task_feature_index
assign_round_robin_shards = parallel.assign_round_robin_shards
merge_tsv_shards = parallel.merge_tsv_shards
process_task_shard = parallel.process_task_shard
run_worker_pool = parallel.run_worker_pool
verify_worker_shard_results = parallel.verify_worker_shard_results


# ======================== PARAMETERS ========================
DUCKDB_MEMORY_LIMIT = "8GB"
DUCKDB_THREADS = 4
MAX_PROJECTION_CORES = 40
# ============================================================

PROJECTION_TRACE_COLUMNS = (
    "reconstruction_id",
    "neo_sj_gene_lineage_id",
    "transcript_id",
    "strand",
    "wt_transcript_nt",
    "mut_transcript_nt",
    "wt_segment_trace",
    "mut_segment_trace",
    "mut_junction_offset0",
)
PROJECTION_SHARD_SCHEMAS = {
    "topology_audit": TOPOLOGY_COLUMNS,
    "reconstruction_exclusions": EXCLUSION_COLUMNS,
    "reference_projection": REFERENCE_PROJECTION_COLUMNS,
    "projection_trace": PROJECTION_TRACE_COLUMNS,
    "segment_provenance": SEGMENT_PROVENANCE_COLUMNS,
}
PROJECTION_CANONICAL_ORDER = {
    "topology_audit": ("neo_sj_gene_lineage_id", "transcript_id"),
    "reconstruction_exclusions": (
        "neo_sj_gene_lineage_id",
        "transcript_id",
        "exclusion_reason",
    ),
    "reference_projection": ("reconstruction_id",),
    "projection_trace": ("reconstruction_id",),
    "segment_provenance": (
        "reconstruction_id",
        "sequence_role",
        "segment_index_1based",
    ),
}
PROJECTION_NUMERIC_ORDER = {
    "topology_audit": (),
    "reconstruction_exclusions": (),
    "reference_projection": (),
    "projection_trace": (),
    "segment_provenance": ("segment_index_1based",),
}


def projection_evidence_tier(topology: str) -> str:
    """Classify how directly a reference transcript anchors the neo-SJ."""
    value = str(topology)
    if value == "ANNOTATED_SJ":
        return "exact_annotated_junction_native_transcript"
    if value == "ES":
        return "tier1_both_annotated_boundaries"
    if value in {"A5.gain", "A5.loss", "A3.gain", "A3.loss"}:
        return "tier2_single_annotated_boundary"
    if value in {"JUNC.WITHIN.EXON", "JUNC.WITHIN.INTRON", "OTHERS"}:
        return "tier3_coordinate_projection_only"
    raise ValueError(f"unsupported Kwok topology for evidence tier: {topology}")


def run_projection_from_tables(
    retained: pd.DataFrame,
    feature_index: pd.DataFrame,
    fetch_sequence: Callable[[str, int, int], str],
    *,
    annotation_index: Mapping[tuple[str, str, str], tuple[object, ...]] | None = None,
) -> dict[str, pd.DataFrame]:
    """Project each eligible lineage onto every compatible transcript model."""
    required = {
        "neo_sj_gene_lineage_id",
        "neo_sj_id",
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "canonical_gene_id",
        "canonical_gene_name",
        "retained_for_s3",
    }
    missing = sorted(required - set(retained.columns))
    if missing:
        raise ValueError(f"S1 retained neo-SJ table missing fields: {missing}")
    eligible = retained.loc[retained["retained_for_s3"].map(_truthy)].copy()
    if annotation_index is None:
        annotations = _build_transcript_annotations(feature_index)
        event_annotation_index = _index_annotations_by_identity(annotations)
    else:
        event_annotation_index = annotation_index
    topology_rows: list[dict[str, object]] = []
    exclusion_rows: list[dict[str, object]] = []
    projection_rows: list[dict[str, object]] = []
    trace_rows: list[dict[str, object]] = []
    segment_rows: list[dict[str, object]] = []

    for _, event in eligible.sort_values("neo_sj_gene_lineage_id").iterrows():
        chromosome = str(event["chromosome"])
        if chromosome not in CANONICAL_CHROMOSOMES:
            exclusion_rows.append(
                _exclusion_row(
                    event,
                    "",
                    "noncanonical_contig_not_supported",
                    (
                        f"{chromosome} is outside the frozen "
                        f"{CANONICAL_CHROMOSOME_RULE} reconstruction namespace"
                    ),
                )
            )
            continue
        compatible, selection_tier, _selection_audit = data.select_annotated_transcripts(
            event,
            event_annotation_index.get(_event_identity_key(event), ()),
        )
        if not compatible:
            exclusion_rows.append(
                _exclusion_row(
                    event,
                    "",
                    "no_exact_annotated_junction_carrier_transcript",
                    (
                        f"No complete protein-coding model remains after {selection_tier} "
                        "and the final transcript span filter; no further tier fallback"
                    ),
                )
            )
            continue

        for annotation in compatible:
            model = annotation.model
            start = int(event["intron_start_1based"])
            end = int(event["intron_end_1based"])
            reconstruction_id = stable_id(
                "REC", event["neo_sj_gene_lineage_id"], model.transcript_id
            )
            try:
                topology = classify_kwok_topology(model, start, end)
            except ValueError as error:
                exclusion_rows.append(
                    _exclusion_row(
                        event,
                        model.transcript_id,
                        _projection_failure_reason(error),
                        _technical_failure_detail("topology", error),
                        reconstruction_id,
                    )
                )
                continue
            topology_rows.append(
                {
                    "neo_sj_gene_lineage_id": event["neo_sj_gene_lineage_id"],
                    "neo_sj_id": event["neo_sj_id"],
                    "canonical_gene_id": event["canonical_gene_id"],
                    "canonical_gene_name": event["canonical_gene_name"],
                    "transcript_id": model.transcript_id,
                    "kwok_topology": topology.type,
                    "topology_note": topology.note,
                    "n_skipped_exons": topology.n_skipped_exons,
                    "transcript_selection": event.get("transcript_selection", selection_tier),
                    "academic_event_label": format_academic_neo_sj_label(
                        str(event["canonical_gene_name"]),
                        model.chromosome,
                        start,
                        end,
                        model.strand,
                        [topology.type],
                    ),
                }
            )
            try:
                rebuilt = reconstruct_transcript(model, start, end, fetch_sequence)
            except (KeyError, OSError, ValueError) as error:
                exclusion_rows.append(
                    _exclusion_row(
                        event,
                        model.transcript_id,
                        _projection_failure_reason(error),
                        _technical_failure_detail("reference_projection", error),
                        reconstruction_id,
                    )
                )
                continue
            if rebuilt.status != "reconstructed":
                exclusion_rows.append(
                    _exclusion_row(
                        event,
                        model.transcript_id,
                        rebuilt.status,
                        rebuilt.note,
                        reconstruction_id,
                    )
                )
                continue
            context = _base_context(event, annotation, topology.type, reconstruction_id)
            try:
                normalized = _segment_provenance_rows(
                    context,
                    "WT_reference",
                    rebuilt.wt_segments,
                    rebuilt.wt_transcript_nt,
                    rebuilt.mut_junction_offset0,
                    fetch_sequence,
                )
                normalized.extend(
                    _segment_provenance_rows(
                        context,
                        "MUT_candidate",
                        rebuilt.mut_segments,
                        rebuilt.mut_transcript_nt,
                        rebuilt.mut_junction_offset0,
                        fetch_sequence,
                    )
                )
            except (KeyError, OSError, ValueError) as error:
                exclusion_rows.append(
                    _exclusion_row(
                        event,
                        model.transcript_id,
                        _projection_failure_reason(error),
                        _technical_failure_detail("segment_provenance", error),
                        reconstruction_id,
                    )
                )
                continue
            projection_rows.append(_reference_projection_row(context, rebuilt))
            segment_rows.extend(normalized)
            trace_rows.append(
                {
                    "reconstruction_id": reconstruction_id,
                    "neo_sj_gene_lineage_id": event["neo_sj_gene_lineage_id"],
                    "transcript_id": model.transcript_id,
                    "strand": model.strand,
                    "wt_transcript_nt": rebuilt.wt_transcript_nt,
                    "mut_transcript_nt": rebuilt.mut_transcript_nt,
                    "wt_segment_trace": _genomic_interval_trace(rebuilt.wt_segments),
                    "mut_segment_trace": _genomic_interval_trace(rebuilt.mut_segments),
                    "mut_junction_offset0": rebuilt.mut_junction_offset0,
                }
            )

    return {
        "topology_audit": pd.DataFrame(topology_rows, columns=TOPOLOGY_COLUMNS),
        "reconstruction_exclusions": pd.DataFrame(exclusion_rows, columns=EXCLUSION_COLUMNS),
        "reference_projection": pd.DataFrame(projection_rows, columns=REFERENCE_PROJECTION_COLUMNS),
        "projection_trace": pd.DataFrame(trace_rows, columns=PROJECTION_TRACE_COLUMNS),
        "segment_provenance": pd.DataFrame(segment_rows, columns=SEGMENT_PROVENANCE_COLUMNS),
    }


def _run_projection_worker(job: Mapping[str, object]) -> dict[str, object]:
    """Run one process-local S1 projection shard."""
    worker_id = int(job["worker_id"])
    tasks = list(job["tasks"])
    task_table = pd.DataFrame(tasks)
    feature_index = select_task_feature_index(
        pd.read_csv(
            Path(str(job["feature_index_path"])),
            sep="\t",
            dtype=str,
            keep_default_na=False,
        ),
        task_table,
    )
    annotations_by_transcript = _build_transcript_annotations(feature_index)
    empty_features = feature_index.iloc[0:0].copy()

    def process_one(task: Mapping[str, object], fasta: IndexedFastaFetcher):
        event = pd.DataFrame(
            [{column: task[column] for column in EVENT_TASK_COLUMNS}],
            columns=EVENT_TASK_COLUMNS,
        )
        event["transcript_selection"] = task["transcript_selection"]
        transcript_id = str(task["transcript_id"])
        if str(task["task_scope"]) == "event_transcript":
            annotation = annotations_by_transcript.get(transcript_id)
            if annotation is None:
                raise ValueError(
                    f"worker task transcript missing from feature index: {transcript_id}"
                )
            task_annotation_index = {
                (
                    annotation.gene_id,
                    annotation.model.chromosome,
                    annotation.model.strand,
                ): (annotation,)
            }
        else:
            task_annotation_index = {}
        outputs = run_projection_from_tables(
            event,
            empty_features,
            fasta.fetch,
            annotation_index=task_annotation_index,
        )
        accepted = len(outputs["reference_projection"])
        excluded = len(outputs["reconstruction_exclusions"])
        if accepted + excluded != 1:
            raise ValueError(
                "each S1 projection task must resolve to exactly one accepted or excluded row"
            )
        return outputs

    return process_task_shard(
        worker_id=worker_id,
        tasks=tasks,
        shard_root=Path(str(job["shard_root"])),
        output_schemas=PROJECTION_SHARD_SCHEMAS,
        task_processor=process_one,
        fasta_factory=lambda: IndexedFastaFetcher(Path(str(job["genome_fasta_path"]))),
    )


def run_projection_bundle_disk_streaming(
    retained: pd.DataFrame,
    feature_index: pd.DataFrame,
    genome_fasta: Path,
    work_root: Path,
    cores: int,
    *,
    tasks: pd.DataFrame | None = None,
    progress=None,
    progress_interval_seconds: float = 30,
) -> dict[str, pd.DataFrame]:
    """Run S1 projection shards and canonically merge them with DuckDB."""
    requested_cores = int(cores)
    if not 1 <= requested_cores <= MAX_PROJECTION_CORES:
        raise ValueError(f"Annotated_SJ projection cores must be within 1-{MAX_PROJECTION_CORES}")
    if progress is None:
        progress = io.log_progress
    if tasks is None:
        progress("COMPUTE compatible transcript tasks")
        tasks = build_reconstruction_tasks(retained, feature_index)
    progress(f"TASKS rows={len(tasks)}")
    if tasks.empty:
        progress("SKIP projection reason=no_admitted_tasks; exporting empty schemas")
        return {
            output_id: pd.DataFrame(columns=columns)
            for output_id, columns in PROJECTION_SHARD_SCHEMAS.items()
        }
    worker_count = min(requested_cores, len(tasks))
    assigned = assign_round_robin_shards(
        tasks,
        worker_count,
        MAX_PROJECTION_CORES,
    )
    selected_features = select_task_feature_index(feature_index, assigned)
    root = Path(work_root).resolve()
    if root == Path(root.anchor):
        raise ValueError(f"Unsafe Annotated_SJ work root: {root}")
    if root.exists():
        raise FileExistsError(f"Annotated_SJ projection work root already exists: {root}")
    root.mkdir(parents=True)
    feature_path = root / "00_task_feature_index.tsv"
    selected_features.to_csv(feature_path, sep="\t", index=False, lineterminator="\n")
    progress(
        f"OUTPUT worker_input path={feature_path} rows={len(selected_features)} "
        f"bytes={feature_path.stat().st_size}"
    )
    shard_root = root / "shards"
    jobs = []
    for worker_id in range(worker_count):
        worker_tasks = assigned.loc[assigned["worker_id"].eq(worker_id)].drop(columns=["worker_id"])
        jobs.append(
            {
                "worker_id": worker_id,
                "tasks": worker_tasks.to_dict("records"),
                "shard_root": str(shard_root),
                "feature_index_path": str(feature_path),
                "genome_fasta_path": str(Path(genome_fasta).resolve()),
            }
        )
    progress(f"COMPUTE projection workers={worker_count} tasks={len(tasks)}")
    results = run_worker_pool(
        jobs,
        _run_projection_worker,
        root / ".done",
        max_workers=worker_count,
        progress=progress,
        progress_interval_seconds=progress_interval_seconds,
    )
    progress("CHECK projection shard schemas and row counts")
    verify_worker_shard_results(
        results,
        shard_root,
        PROJECTION_SHARD_SCHEMAS,
        expected_worker_count=worker_count,
    )
    merged_root = root / "merged"
    outputs: dict[str, pd.DataFrame] = {}
    for output_id, columns in PROJECTION_SHARD_SCHEMAS.items():
        output_path = merged_root / f"{output_id}.tsv"
        progress(f"COMPUTE merge table={output_id}")
        merged = merge_tsv_shards(
            [
                shard_root / f"worker_{worker_id:03d}" / f"{output_id}.tsv"
                for worker_id in range(worker_count)
            ],
            output_path,
            columns,
            PROJECTION_CANONICAL_ORDER[output_id],
            PROJECTION_NUMERIC_ORDER[output_id],
            DUCKDB_MEMORY_LIMIT,
            min(DUCKDB_THREADS, requested_cores),
        )
        outputs[output_id] = pd.read_csv(output_path, sep="\t", dtype=str, keep_default_na=False)
        progress(
            f"OUTPUT merged path={output_path} rows={merged['row_count']} "
            f"bytes={output_path.stat().st_size}"
        )
    return outputs
