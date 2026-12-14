# Biological logic | Annotated splice junctions | S1 Event and transcript interpretation
# Enumerate every same-gene, same-strand model whose adjacent exons end at intron start minus one
# and begin at intron end plus one.
# Do not rank carriers by expression at this step.
# Preserve noncoding or incomplete models for explicit downstream assessment of
# coding eligibility.

"""03: S1 transcript-model preparation and projection provenance tables."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

from importlib import import_module

io = import_module("01_io")
projection = import_module("02_projection")
format_academic_neo_sj_label = io.format_academic_neo_sj_label
require_columns = io.require_columns
stable_id = io.stable_id
GenomicSegment = projection.GenomicSegment
TranscriptModel = projection.TranscriptModel
NONADJACENT_SINGLE_SHARED_BOUNDARY_PROJECTION = (
    projection.NONADJACENT_SINGLE_SHARED_BOUNDARY_PROJECTION
)


# ======================== PARAMETERS ========================
CANONICAL_CHROMOSOMES = tuple(f"chr{index}" for index in range(1, 23)) + (
    "chrX",
    "chrY",
)
CANONICAL_CHROMOSOME_RULE = "chr1-22;chrX;chrY"
VALID_DNA = frozenset("ACGTN")
SEGMENT_COORDINATE_CONVENTION = "genomic_1based_closed;transcript_0based_half_open"
# ============================================================

TOPOLOGY_COLUMNS = (
    "neo_sj_gene_lineage_id",
    "neo_sj_id",
    "canonical_gene_id",
    "canonical_gene_name",
    "transcript_id",
    "kwok_topology",
    "topology_note",
    "n_skipped_exons",
    "academic_event_label",
    "transcript_selection",
)
EXCLUSION_COLUMNS = (
    "reconstruction_id",
    "neo_sj_gene_lineage_id",
    "neo_sj_id",
    "canonical_gene_id",
    "transcript_id",
    "exclusion_reason",
    "exclusion_detail",
)
REFERENCE_PROJECTION_COLUMNS = (
    "reconstruction_id",
    "neo_sj_gene_lineage_id",
    "neo_sj_id",
    "canonical_gene_id",
    "canonical_gene_name",
    "transcript_id",
    "chromosome",
    "strand",
    "kwok_topology",
    "projection_status",
    "projection_model",
    "projection_context",
    "junction_evidence",
    "reference_model_evidence",
    "projection_assumption",
    "full_length_observed",
    "mut_junction_offset0",
)
SEGMENT_PROVENANCE_COLUMNS = (
    "segment_provenance_id",
    "reconstruction_id",
    "neo_sj_gene_lineage_id",
    "transcript_id",
    "sequence_role",
    "segment_index_1based",
    "segment_feature",
    "source_feature_type",
    "source_feature_id",
    "genomic_start_1based",
    "genomic_end_1based",
    "strand",
    "transcript_start0",
    "transcript_end0",
    "segment_length_nt",
    "junction_role",
    "coordinate_convention",
    "segment_nt_sha256",
)
EVENT_TASK_COLUMNS = (
    "neo_sj_gene_lineage_id",
    "neo_sj_id",
    "chromosome",
    "strand",
    "intron_start_1based",
    "intron_end_1based",
    "canonical_gene_id",
    "canonical_gene_name",
    "retained_for_s3",
)


@dataclass(frozen=True)
class TranscriptAnnotation:
    """Combine one sequence model with GTF gene and CDS-phase metadata."""

    model: TranscriptModel
    gene_id: str
    gene_name: str
    first_cds_phase: int
    source_expressed: bool = False


def _truthy(value: object) -> bool:
    """Interpret stable TSV boolean values without string truthiness."""
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in {"true", "1", "yes"}


def _genomic_interval_trace(
    segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
) -> str:
    """Serialize transcript-ordered genomic segments for downstream audit."""
    return ";".join(f"{segment.feature}:{segment.start}-{segment.end}" for segment in segments)


def _build_transcript_annotations(
    feature_index: pd.DataFrame,
) -> dict[str, TranscriptAnnotation]:
    """Build versioned protein-coding transcript models from the S1 index."""
    required = {
        "chromosome",
        "feature",
        "start",
        "end",
        "strand",
        "phase",
        "gene_id",
        "transcript_id",
        "gene_name",
        "exon_number",
    }
    require_columns(feature_index, required, "S1 protein-coding feature index")
    annotations: dict[str, TranscriptAnnotation] = {}
    for transcript_id, rows in feature_index.groupby("transcript_id", sort=True):
        transcript_rows = rows.loc[rows["feature"] == "transcript"]
        exon_rows = rows.loc[rows["feature"] == "exon"].copy()
        cds_rows = rows.loc[rows["feature"] == "CDS"].copy()
        if transcript_rows.empty or exon_rows.empty:
            continue
        chromosome_values = set(rows["chromosome"].astype(str))
        strand_values = set(rows["strand"].astype(str))
        gene_values = set(rows["gene_id"].astype(str))
        if not (len(chromosome_values) == len(strand_values) == len(gene_values) == 1):
            continue
        chromosome = next(iter(chromosome_values))
        strand = next(iter(strand_values))
        gene_id = next(iter(gene_values))
        gene_name = sorted(set(rows["gene_name"].astype(str)))[0]
        exons = tuple(
            GenomicSegment(
                int(row.start),
                int(row.end),
                "exon",
                "exon",
                _gtf_feature_id(str(transcript_id), "exon", row),
                str(row.exon_number),
            )
            for row in exon_rows.itertuples(index=False)
        )
        cds = tuple(
            GenomicSegment(
                int(row.start),
                int(row.end),
                "CDS",
                "CDS",
                _gtf_feature_id(str(transcript_id), "CDS", row),
                str(row.exon_number),
            )
            for row in cds_rows.itertuples(index=False)
        )
        ordered_cds_rows = cds_rows.sort_values(
            ["start", "end"],
            ascending=strand == "+",
            kind="stable",
        )
        first_phase_text = str(ordered_cds_rows.iloc[0]["phase"]) if not cds_rows.empty else "-1"
        if first_phase_text not in {"0", "1", "2", "-1"}:
            first_phase_text = "-1"
        annotations[str(transcript_id)] = TranscriptAnnotation(
            model=TranscriptModel(
                transcript_id=str(transcript_id),
                chromosome=chromosome,
                strand=strand,
                exons=exons,
                cds=cds,
            ),
            gene_id=gene_id,
            gene_name=gene_name,
            first_cds_phase=int(first_phase_text),
            source_expressed=(
                "ssnip_source_transcript" in rows.columns
                and _truthy(rows.iloc[0]["ssnip_source_transcript"])
            ),
        )
    return annotations


def _gtf_feature_id(
    transcript_id: str,
    feature_type: str,
    row: object,
) -> str:
    """Build a stable source-feature ID from fields retained in the S1 index."""
    exon_number = str(getattr(row, "exon_number", "")).strip()
    if exon_number.lower() in {"", ".", "nan", "none"}:
        exon_number = "unassigned"
    return (
        f"{transcript_id}:{feature_type}:{exon_number}:"
        f"{int(getattr(row, 'start'))}-{int(getattr(row, 'end'))}"
    )


def _provides_shared_neojunction_boundary(
    event: pd.Series,
    annotation: TranscriptAnnotation,
) -> bool:
    """Return whether one GTF exon edge anchors the exact neo-SJ."""
    intron_start = int(event["intron_start_1based"])
    intron_end = int(event["intron_end_1based"])
    left_exon_flank = intron_start - 1
    right_exon_flank = intron_end + 1
    return any(
        exon.end == left_exon_flank or exon.start == right_exon_flank
        for exon in annotation.model.exons
    )


def _contains_neojunction_within_one_exon(
    event: pd.Series,
    annotation: TranscriptAnnotation,
) -> bool:
    """Return whether both cryptic splice boundaries lie within one exon."""
    intron_start = int(event["intron_start_1based"])
    intron_end = int(event["intron_end_1based"])
    left_splice_boundary = intron_start - 1
    right_splice_boundary = intron_end + 1
    return (
        sum(
            exon.start <= left_splice_boundary < right_splice_boundary <= exon.end
            for exon in annotation.model.exons
        )
        == 1
    )


def _compatible_transcript_annotations(
    event: pd.Series,
    candidates: list[TranscriptAnnotation] | tuple[TranscriptAnnotation, ...],
) -> list[TranscriptAnnotation]:
    """Return all models containing the exact annotated junction."""
    selected, _tier, _audit = select_annotated_transcripts(event, candidates)
    return selected


def select_annotated_transcripts(event, candidates):
    """Select all same-gene models with the exact adjacent-exon junction."""
    identity = (str(event["canonical_gene_id"]), str(event["chromosome"]), str(event["strand"]))
    start, end = int(event["intron_start_1based"]), int(event["intron_end_1based"])
    selected, audit = [], []
    selection = "all_exact_annotated_junction_carrier_transcripts"
    for annotation in sorted(candidates, key=lambda a: a.model.transcript_id):
        model = annotation.model
        if (annotation.gene_id, model.chromosome, model.strand) != identity:
            continue
        exons = sorted(model.exons, key=lambda exon: (exon.start, exon.end))
        contains = any(
            left.end + 1 == start and right.start - 1 == end
            for left, right in zip(exons, exons[1:])
        )
        if contains:
            selected.append(annotation)
        audit.append(
            {
                "neo_sj_gene_lineage_id": event.get("neo_sj_gene_lineage_id", ""),
                "transcript_id": model.transcript_id,
                "source_expressed_and_spanning": "not_used",
                "shared_boundary": contains,
                "spans_junction": contains,
                "transcript_selection": selection,
                "selected": contains,
                "selection_reason": "contains_exact_annotated_junction"
                if contains
                else "does_not_contain_exact_annotated_junction",
            }
        )
    return selected, selection, audit


def _index_annotations_by_identity(
    annotations: dict[str, TranscriptAnnotation],
) -> dict[tuple[str, str, str], tuple[TranscriptAnnotation, ...]]:
    """Index transcript models by the identity fields required for compatibility."""
    grouped: dict[tuple[str, str, str], list[TranscriptAnnotation]] = {}
    for annotation in annotations.values():
        key = (
            annotation.gene_id,
            annotation.model.chromosome,
            annotation.model.strand,
        )
        grouped.setdefault(key, []).append(annotation)
    return {
        key: tuple(
            sorted(
                values,
                key=lambda annotation: annotation.model.transcript_id,
            )
        )
        for key, values in grouped.items()
    }


def _event_identity_key(event: pd.Series) -> tuple[str, str, str]:
    """Return the exact transcript-compatibility identity for one neo-SJ event."""
    return (
        str(event["canonical_gene_id"]),
        str(event["chromosome"]),
        str(event["strand"]),
    )


def _select_event_feature_index(
    feature_index: pd.DataFrame,
    events: pd.DataFrame,
) -> pd.DataFrame:
    """Prune S1 features to genes that can contribute to the current events."""
    require_columns(feature_index, {"gene_id"}, "S1 protein-coding feature index")
    require_columns(events, {"canonical_gene_id"}, "eligible neo-SJ events")
    gene_ids = set(events["canonical_gene_id"].astype(str))
    if not gene_ids:
        return feature_index.iloc[0:0].copy()
    return feature_index.loc[feature_index["gene_id"].astype(str).isin(gene_ids)].copy()


def select_task_feature_index(
    feature_index: pd.DataFrame,
    tasks: pd.DataFrame,
) -> pd.DataFrame:
    """Prune S1 features once to the transcript IDs assigned to a worker set."""
    require_columns(feature_index, {"transcript_id"}, "S1 protein-coding feature index")
    require_columns(tasks, {"task_scope", "transcript_id"}, "S1 task manifest")
    transcript_tasks = tasks.loc[tasks["task_scope"].astype(str).eq("event_transcript")]
    transcript_ids = set(transcript_tasks["transcript_id"].astype(str))
    transcript_ids.discard("")
    if not transcript_ids:
        return feature_index.iloc[0:0].copy()
    selected = feature_index.loc[
        feature_index["transcript_id"].astype(str).isin(transcript_ids)
    ].copy()
    observed = set(selected["transcript_id"].astype(str))
    missing = sorted(transcript_ids - observed)
    if missing:
        raise ValueError("S1 task transcripts missing from feature index: " + ",".join(missing))
    return selected


def build_reconstruction_tasks(
    retained: pd.DataFrame,
    feature_index: pd.DataFrame,
    routing_audit: list | None = None,
) -> pd.DataFrame:
    """Expand eligible S0 lineages into deterministic event-by-transcript tasks."""
    require_columns(retained, set(EVENT_TASK_COLUMNS), "S2 retained neo-SJ table")
    eligible = retained.loc[retained["retained_for_s3"].map(_truthy)].copy()
    if eligible["neo_sj_gene_lineage_id"].astype(str).duplicated().any():
        raise ValueError("S2 retained table contains duplicate lineage IDs")
    relevant_features = _select_event_feature_index(feature_index, eligible)
    annotations = _build_transcript_annotations(relevant_features)
    annotation_index = _index_annotations_by_identity(annotations)
    rows: list[dict[str, object]] = []
    for _, event in eligible.sort_values("neo_sj_gene_lineage_id", kind="stable").iterrows():
        compatible, tier, audit = select_annotated_transcripts(
            event, annotation_index.get(_event_identity_key(event), ())
        )
        if str(event["chromosome"]) not in CANONICAL_CHROMOSOMES:
            compatible = []
        if routing_audit is not None:
            routing_audit.extend(audit)
        task_models: list[tuple[str, str]] = (
            [(annotation.model.transcript_id, "event_transcript") for annotation in compatible]
            if compatible
            else [("", "event_level")]
        )
        for transcript_id, task_scope in task_models:
            task_token = transcript_id or "event_level"
            rows.append(
                {
                    "reconstruction_task_id": stable_id(
                        "S1TASK",
                        event["neo_sj_gene_lineage_id"],
                        task_token,
                    ),
                    "task_scope": task_scope,
                    "transcript_id": transcript_id,
                    "transcript_selection": tier,
                    **{column: event[column] for column in EVENT_TASK_COLUMNS},
                }
            )
    task_columns = (
        "reconstruction_task_id",
        "task_scope",
        "transcript_id",
        "transcript_selection",
        *EVENT_TASK_COLUMNS,
    )
    tasks = pd.DataFrame(rows, columns=task_columns)
    if tasks.empty:
        return tasks
    return tasks.sort_values(
        ["neo_sj_gene_lineage_id", "transcript_id", "reconstruction_task_id"],
        kind="stable",
    ).reset_index(drop=True)


def _base_context(
    event: pd.Series,
    annotation: TranscriptAnnotation,
    topology: str,
    reconstruction_id: str,
) -> dict[str, object]:
    """Build common lineage fields for S1 detail outputs."""
    return {
        "reconstruction_id": reconstruction_id,
        "neo_sj_gene_lineage_id": str(event["neo_sj_gene_lineage_id"]),
        "neo_sj_id": str(event["neo_sj_id"]),
        "canonical_gene_id": str(event["canonical_gene_id"]),
        "canonical_gene_name": str(event["canonical_gene_name"]),
        "transcript_id": annotation.model.transcript_id,
        "chromosome": annotation.model.chromosome,
        "strand": annotation.model.strand,
        "kwok_topology": topology,
    }


def _reference_projection_row(
    context: dict[str, object],
    rebuilt: object,
) -> dict[str, object]:
    """Normalize one native annotated transcript assembly."""
    return {
        **context,
        "projection_status": rebuilt.status,
        "projection_model": rebuilt.projection_model,
        "projection_context": rebuilt.projection_context,
        "junction_evidence": rebuilt.junction_evidence,
        "reference_model_evidence": rebuilt.reference_model_evidence,
        "projection_assumption": rebuilt.projection_assumption,
        "full_length_observed": rebuilt.full_length_observed,
        "mut_junction_offset0": rebuilt.mut_junction_offset0,
    }


def _oriented_segment_nt(
    chromosome: str,
    segment: GenomicSegment,
    strand: str,
    fetch_sequence: Callable[[str, int, int], str],
) -> str:
    """Fetch one genomic segment and orient it in transcript direction."""
    sequence = str(fetch_sequence(chromosome, segment.start, segment.end)).upper()
    if len(sequence) != segment.length:
        raise ValueError("genome fetcher returned an unexpected segment length")
    if set(sequence).difference(VALID_DNA):
        raise ValueError("genome fetcher returned invalid DNA bases")
    return str(Seq(sequence).reverse_complement()) if strand == "-" else sequence


def _junction_role(
    sequence_role: str,
    transcript_start0: int,
    transcript_end0: int,
    mut_junction_offset0: int | None,
) -> str:
    """Describe how one segment relates to the projected neo-SJ."""
    if sequence_role == "WT_reference":
        return "reference_path_segment"
    if mut_junction_offset0 is None:
        return "candidate_path_segment"
    if transcript_end0 == int(mut_junction_offset0):
        return "neo_sj_donor_side"
    if transcript_start0 == int(mut_junction_offset0):
        return "neo_sj_acceptor_side"
    return "candidate_flanking_segment"


def _segment_provenance_rows(
    context: dict[str, object],
    sequence_role: str,
    segments: tuple[GenomicSegment, ...],
    transcript_nt: str,
    mut_junction_offset0: int | None,
    fetch_sequence: Callable[[str, int, int], str],
) -> list[dict[str, object]]:
    """Normalize and independently round-trip one projected transcript path."""
    rows: list[dict[str, object]] = []
    transcript_offset0 = 0
    chromosome = str(context["chromosome"])
    strand = str(context["strand"])
    reconstruction_id = str(context["reconstruction_id"])
    for index, segment in enumerate(segments, start=1):
        transcript_start0 = transcript_offset0
        transcript_end0 = transcript_start0 + segment.length
        segment_nt = _oriented_segment_nt(
            chromosome,
            segment,
            strand,
            fetch_sequence,
        )
        if transcript_nt[transcript_start0:transcript_end0] != segment_nt:
            raise ValueError("segment sequence does not round-trip to transcript")
        source_feature_type = segment.source_feature_type or "unresolved_feature"
        source_feature_id = segment.source_feature_id or (
            f"{chromosome}:{strand}:{segment.start}-{segment.end}:{source_feature_type}"
        )
        rows.append(
            {
                "segment_provenance_id": stable_id(
                    "SEG",
                    reconstruction_id,
                    sequence_role,
                    index,
                ),
                "reconstruction_id": reconstruction_id,
                "neo_sj_gene_lineage_id": context["neo_sj_gene_lineage_id"],
                "transcript_id": context["transcript_id"],
                "sequence_role": sequence_role,
                "segment_index_1based": index,
                "segment_feature": segment.feature,
                "source_feature_type": source_feature_type,
                "source_feature_id": source_feature_id,
                "genomic_start_1based": segment.start,
                "genomic_end_1based": segment.end,
                "strand": strand,
                "transcript_start0": transcript_start0,
                "transcript_end0": transcript_end0,
                "segment_length_nt": segment.length,
                "junction_role": _junction_role(
                    sequence_role,
                    transcript_start0,
                    transcript_end0,
                    mut_junction_offset0,
                ),
                "coordinate_convention": SEGMENT_COORDINATE_CONVENTION,
                # Compatibility column retained; file/sequence hashing is disabled.
                "segment_nt_sha256": "not_computed",
            }
        )
        transcript_offset0 = transcript_end0
    if transcript_offset0 != len(transcript_nt):
        raise ValueError("segment coordinates do not cover the complete transcript")
    return rows


def _exclusion_row(
    event: pd.Series,
    transcript_id: str,
    reason: str,
    detail: str,
    reconstruction_id: str | None = None,
) -> dict[str, object]:
    """Build one explicit transcript-specific reconstruction exclusion."""
    trace_id = reconstruction_id or stable_id(
        "REC",
        event["neo_sj_gene_lineage_id"],
        transcript_id or "event_level",
    )
    return {
        "reconstruction_id": trace_id,
        "neo_sj_gene_lineage_id": str(event["neo_sj_gene_lineage_id"]),
        "neo_sj_id": str(event["neo_sj_id"]),
        "canonical_gene_id": str(event["canonical_gene_id"]),
        "transcript_id": transcript_id,
        "exclusion_reason": reason,
        "exclusion_detail": detail,
    }


def _projection_failure_reason(error: BaseException) -> str:
    """Classify expected projection failures without masking code defects."""
    message = str(error).lower()
    if NONADJACENT_SINGLE_SHARED_BOUNDARY_PROJECTION in message:
        return NONADJACENT_SINGLE_SHARED_BOUNDARY_PROJECTION
    if isinstance(error, (KeyError, OSError)) or any(
        token in message for token in ("fasta", "genome fetcher", "sequence length")
    ):
        return "fasta_sequence_extraction_failed"
    return "invalid_reference_projection"


def _technical_failure_detail(stage: str, error: BaseException) -> str:
    """Format a stable transcript-specific technical exclusion detail."""
    return f"stage={stage};error={type(error).__name__}: {error}"


class IndexedFastaFetcher:
    """Provide 1-based closed FASTA access with one explicit backend."""

    def __init__(self, fasta_path: Path):
        if not fasta_path.is_file():
            raise FileNotFoundError(f"required genome FASTA not found: {fasta_path}")
        self.path = fasta_path
        self.backend = ""
        self._handle = None
        try:
            import pysam
        except ImportError:
            self._handle = SeqIO.index(str(fasta_path), "fasta")
            self.backend = "Bio.SeqIO.index"
        else:
            # An installed but unusable pysam backend is an environment error;
            # silently switching parsers would mask a broken FASTA/index pair.
            self._handle = pysam.FastaFile(str(fasta_path))
            self.backend = "pysam.FastaFile"

    def fetch(self, chromosome: str, start_1based: int, end_1based: int) -> str:
        """Fetch one exact 1-based closed genomic interval."""
        start = int(start_1based)
        end = int(end_1based)
        if start < 1 or end < start:
            raise ValueError("FASTA interval must be positive and ascending")
        if self.backend == "pysam.FastaFile":
            sequence = self._handle.fetch(chromosome, start - 1, end)
        else:
            if chromosome not in self._handle:
                raise KeyError(f"chromosome not found in FASTA: {chromosome}")
            sequence = str(self._handle[chromosome].seq[start - 1 : end])
        if len(sequence) != end - start + 1:
            raise ValueError("FASTA fetch returned an unexpected sequence length")
        return str(sequence).upper()

    def close(self) -> None:
        """Close the active indexed FASTA backend."""
        if self._handle is not None:
            self._handle.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()
        return False
