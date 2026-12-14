#!/usr/bin/env python3
# Biological logic | Neojunctions | S1 Event and transcript interpretation
# Classify a junction against a transcript's exon and intron geometry, then reconstruct the
# reference and projected sequences in transcriptional order.
# Reverse-complement negative-strand segments and preserve the exact splice boundary.
# Incompatible topology must not produce an invented sequence.

"""Kwok topology classification and deterministic transcript reconstruction."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

# ============================================================
# Script: 02_projection.py
# Purpose: Classify Kwok topology and build WT/MUT reference projections.
# Input: Versioned transcript models, neo-SJ intron coordinates, genome fetcher.
# Output: Immutable topology and reconstruction records.
# Env: Python 3.10+
# Author: Junhao Huang
# Date: 2026-07-12
# ============================================================

# ======================== PARAMETERS ========================
KWOK_TYPES = {
    "ES",
    "A5.gain",
    "A5.loss",
    "A3.gain",
    "A3.loss",
    "JUNC.WITHIN.EXON",
    "JUNC.WITHIN.INTRON",
    "OTHERS",
}
RECONSTRUCTED_STATUS = "reconstructed"
INVALID_PROJECTION_STATUS = "invalid_reference_projection"
NONADJACENT_SINGLE_SHARED_BOUNDARY_PROJECTION = "nonadjacent_single_shared_boundary_projection"
DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
PROJECTION_MODEL = "SSNIP_reference_projection"
JUNCTION_EVIDENCE = "short_read_split_reads_support_neo_sj_coordinates"
REFERENCE_MODEL_EVIDENCE = "GENCODE_v49_gene_transcript_exon_CDS_phase"
PROJECTION_ASSUMPTION = "SSNIP_coordinate_editing_reference_projection"
PROJECTION_CONTEXT_BY_TOPOLOGY = {
    "ES": "canonical_boundary_projection",
    "A5.gain": "single_cryptic_boundary_projection",
    "A5.loss": "single_cryptic_boundary_projection",
    "A3.gain": "single_cryptic_boundary_projection",
    "A3.loss": "single_cryptic_boundary_projection",
    "JUNC.WITHIN.EXON": "same_exon_cryptic_intron_projection",
    "JUNC.WITHIN.INTRON": "double_intronic_boundary_projection",
    "OTHERS": "other_ssnip_projection",
}
INTRONIC_LEFT_SEGMENT = "ssnip_projected_intronic_left_segment"
INTRONIC_RIGHT_SEGMENT = "ssnip_projected_intronic_right_segment"
# ============================================================


@dataclass(frozen=True)
class GenomicSegment:
    """Represent one 1-based closed genomic transcript segment."""

    start: int
    end: int
    feature: str
    source_feature_type: str = ""
    source_feature_id: str = ""
    source_feature_number: str = ""

    @property
    def length(self) -> int:
        """Return segment nucleotide length."""
        return self.end - self.start + 1


@dataclass(frozen=True)
class TranscriptModel:
    """Represent one versioned strand-specific transcript model."""

    transcript_id: str
    chromosome: str
    strand: str
    exons: tuple[GenomicSegment, ...]
    cds: tuple[GenomicSegment, ...]


@dataclass(frozen=True)
class TopologyCall:
    """Represent one transcript-specific Kwok topology call."""

    type: str
    note: str
    n_skipped_exons: int


@dataclass(frozen=True)
class ReconstructionResult:
    """Represent one deterministic reference-projected candidate transcript."""

    status: str
    note: str
    wt_segments: tuple[GenomicSegment, ...]
    mut_segments: tuple[GenomicSegment, ...]
    wt_transcript_nt: str
    mut_transcript_nt: str
    mut_junction_offset0: int | None
    projection_model: str = PROJECTION_MODEL
    projection_context: str = ""
    junction_evidence: str = JUNCTION_EVIDENCE
    reference_model_evidence: str = REFERENCE_MODEL_EVIDENCE
    projection_assumption: str = PROJECTION_ASSUMPTION
    full_length_observed: bool = False


def reverse_complement(sequence: str) -> str:
    """Return an uppercase reverse complement."""
    return sequence.translate(DNA_COMPLEMENT)[::-1].upper()


def projection_context_for_topology(topology_type: str) -> str:
    """Map one frozen Kwok topology to its SSNIP projection context."""
    try:
        return PROJECTION_CONTEXT_BY_TOPOLOGY[str(topology_type)]
    except KeyError as error:
        raise ValueError(f"unknown Kwok topology: {topology_type}") from error


def _validated_exons(model: TranscriptModel) -> list[GenomicSegment]:
    """Return genomic-order non-overlapping exons or reject the model."""
    if model.strand not in {"+", "-"}:
        raise ValueError("transcript strand must be + or -")
    if not model.transcript_id or not model.chromosome:
        raise ValueError("transcript identity and chromosome must be nonblank")
    exons = sorted(model.exons, key=lambda segment: (segment.start, segment.end))
    if not exons:
        raise ValueError("transcript must contain at least one exon")
    for exon in exons:
        if exon.start < 1 or exon.end < exon.start or exon.feature != "exon":
            raise ValueError("transcript exon coordinates are invalid")
    for left, right in zip(exons, exons[1:], strict=False):
        if right.start <= left.end:
            raise ValueError("transcript exons overlap")
    return exons


def _canonical_introns(
    exons: list[GenomicSegment],
) -> list[tuple[int, int, int]]:
    """Return genomic introns as start, end, left-exon index."""
    introns = []
    for index, (left, right) in enumerate(zip(exons, exons[1:], strict=False)):
        start = left.end + 1
        end = right.start - 1
        if start <= end:
            introns.append((start, end, index))
    return introns


def _strict_container(
    intervals: list[tuple[int, int, int]],
    start: int,
    end: int,
) -> tuple[int, int, int] | None:
    """Return one interval strictly containing both junction coordinates."""
    matches = [
        interval
        for interval in intervals
        if interval[0] < start < interval[1] and interval[0] < end < interval[1]
    ]
    return matches[0] if len(matches) == 1 else None


def _source_feature_id(segment: GenomicSegment) -> str:
    """Return a nonblank stable source-feature identifier."""
    return segment.source_feature_id or f"{segment.feature}:{segment.start}-{segment.end}"


def _intron_source_id(left: GenomicSegment, right: GenomicSegment) -> str:
    """Identify one reference intron through its flanking exon sources."""
    return f"intron_between_{_source_feature_id(left)}_and_{_source_feature_id(right)}"


def _exon_label(
    exons: list[GenomicSegment],
    genomic_index: int,
    strand: str,
) -> str:
    """Return a transcript-oriented exon label, preferring the GTF exon number."""
    source_number = str(exons[genomic_index].source_feature_number).strip()
    if source_number and source_number.lower() not in {".", "nan", "none"}:
        return f"E{source_number}"
    ordinal = genomic_index + 1 if strand == "+" else len(exons) - genomic_index
    return f"E{ordinal}"


def _intron_label(
    exons: list[GenomicSegment],
    genomic_left_exon_index: int,
    strand: str,
) -> str:
    """Return a transcript-oriented intron ordinal for one genomic exon gap."""
    ordinal = (
        genomic_left_exon_index + 1 if strand == "+" else len(exons) - genomic_left_exon_index - 1
    )
    return f"I{ordinal}"


def classify_kwok_topology(
    model: TranscriptModel,
    intron_start_1based: int,
    intron_end_1based: int,
) -> TopologyCall:
    """Translate the Kwok eight-category coordinate decision tree."""
    exons = _validated_exons(model)
    start = int(intron_start_1based)
    end = int(intron_end_1based)
    if start < 1 or end < start:
        raise ValueError("neo-SJ intron coordinates must be positive and ascending")
    introns = _canonical_introns(exons)
    left_exact = [index for index, exon in enumerate(exons) if exon.end == start - 1]
    right_exact = [index for index, exon in enumerate(exons) if exon.start == end + 1]
    skipped = [exon for exon in exons if start < exon.start and exon.end < end]

    if len(left_exact) == 1 and len(right_exact) == 1 and len(skipped) >= 1:
        return TopologyCall(
            type="ES",
            note=(
                f"lt.{_exon_label(exons, left_exact[0], model.strand)}-"
                f"rt.{_exon_label(exons, right_exact[0], model.strand)}"
            ),
            n_skipped_exons=len(skipped),
        )

    if len(right_exact) == 1:
        right_index = right_exact[0]
        containing_introns = [
            index
            for intron_start, intron_end, index in introns
            if intron_start <= start <= intron_end
        ]
        gain = containing_introns == [right_index - 1]
        if gain:
            topology = "A5.gain" if model.strand == "+" else "A3.gain"
        else:
            # SSNIP labels all non-adjacent-intron single-boundary cases as loss.
            topology = "A5.loss" if model.strand == "+" else "A3.loss"
        return TopologyCall(
            type=topology,
            note=(f"left.{start}-rt.{_exon_label(exons, right_index, model.strand)}"),
            n_skipped_exons=len(skipped),
        )

    if len(left_exact) == 1:
        left_index = left_exact[0]
        containing_introns = [
            index
            for intron_start, intron_end, index in introns
            if intron_start <= end <= intron_end
        ]
        gain = containing_introns == [left_index]
        if gain:
            topology = "A3.gain" if model.strand == "+" else "A5.gain"
        else:
            # SSNIP labels all non-adjacent-intron single-boundary cases as loss.
            topology = "A3.loss" if model.strand == "+" else "A5.loss"
        return TopologyCall(
            type=topology,
            note=(f"lt.{_exon_label(exons, left_index, model.strand)}-right.{end}"),
            n_skipped_exons=len(skipped),
        )

    exon_intervals = [(exon.start, exon.end, index) for index, exon in enumerate(exons)]
    exon_container = _strict_container(exon_intervals, start, end)
    if exon_container is not None:
        return TopologyCall(
            type="JUNC.WITHIN.EXON",
            note=(f"within.{_exon_label(exons, exon_container[2], model.strand).lower()}"),
            n_skipped_exons=0,
        )
    intron_container = _strict_container(introns, start, end)
    if intron_container is not None:
        return TopologyCall(
            type="JUNC.WITHIN.INTRON",
            note=(f"within.{_intron_label(exons, intron_container[2], model.strand).lower()}"),
            n_skipped_exons=0,
        )
    return TopologyCall(
        type="OTHERS",
        note=f"left.{start}-right.{end}",
        n_skipped_exons=0,
    )


def _transcript_order(exons: list[GenomicSegment], strand: str) -> list[GenomicSegment]:
    """Return exons in transcript 5-prime to 3-prime order."""
    return list(reversed(exons)) if strand == "-" else list(exons)


def _segment_sequence(
    chromosome: str,
    segment: GenomicSegment,
    strand: str,
    fetch_sequence: Callable[[str, int, int], str],
) -> str:
    """Fetch one segment and orient it in transcript direction."""
    sequence = str(fetch_sequence(chromosome, segment.start, segment.end)).upper()
    if len(sequence) != segment.length:
        raise ValueError("genome fetcher returned an unexpected sequence length")
    return reverse_complement(sequence) if strand == "-" else sequence


def _assemble_segments(
    model: TranscriptModel,
    segments: list[GenomicSegment],
    fetch_sequence: Callable[[str, int, int], str],
) -> str:
    """Assemble genomic segments in their supplied transcript order."""
    return "".join(
        _segment_sequence(model.chromosome, segment, model.strand, fetch_sequence)
        for segment in segments
    )


def _prefix_to_coordinate(
    ordered_exons: list[GenomicSegment],
    coordinate: int,
    strand: str,
) -> list[GenomicSegment] | None:
    """Build transcript prefix ending at an exon or intron coordinate."""
    prefix: list[GenomicSegment] = []
    for index, exon in enumerate(ordered_exons):
        if exon.start <= coordinate <= exon.end:
            if strand == "+":
                prefix.append(
                    GenomicSegment(
                        exon.start,
                        coordinate,
                        "exon_partial",
                        exon.source_feature_type or "exon",
                        _source_feature_id(exon),
                    )
                )
            else:
                prefix.append(
                    GenomicSegment(
                        coordinate,
                        exon.end,
                        "exon_partial",
                        exon.source_feature_type or "exon",
                        _source_feature_id(exon),
                    )
                )
            return prefix
        prefix.append(exon)
        if index == len(ordered_exons) - 1:
            continue
        next_exon = ordered_exons[index + 1]
        if strand == "+":
            gap_start, gap_end = exon.end + 1, next_exon.start - 1
            if gap_start <= coordinate <= gap_end:
                prefix.append(
                    GenomicSegment(
                        gap_start,
                        coordinate,
                        INTRONIC_LEFT_SEGMENT,
                        "intron",
                        _intron_source_id(exon, next_exon),
                    )
                )
                return prefix
        else:
            gap_start, gap_end = next_exon.end + 1, exon.start - 1
            if gap_start <= coordinate <= gap_end:
                prefix.append(
                    GenomicSegment(
                        coordinate,
                        gap_end,
                        INTRONIC_RIGHT_SEGMENT,
                        "intron",
                        _intron_source_id(next_exon, exon),
                    )
                )
                return prefix
    return None


def _suffix_from_coordinate(
    ordered_exons: list[GenomicSegment],
    coordinate: int,
    strand: str,
) -> list[GenomicSegment] | None:
    """Build transcript suffix starting at an exon or intron coordinate."""
    for index, exon in enumerate(ordered_exons):
        if exon.start <= coordinate <= exon.end:
            if strand == "+":
                first = GenomicSegment(
                    coordinate,
                    exon.end,
                    "exon_partial",
                    exon.source_feature_type or "exon",
                    _source_feature_id(exon),
                )
            else:
                first = GenomicSegment(
                    exon.start,
                    coordinate,
                    "exon_partial",
                    exon.source_feature_type or "exon",
                    _source_feature_id(exon),
                )
            return [first, *ordered_exons[index + 1 :]]
        if index == len(ordered_exons) - 1:
            continue
        next_exon = ordered_exons[index + 1]
        if strand == "+":
            gap_start, gap_end = exon.end + 1, next_exon.start - 1
            if gap_start <= coordinate <= gap_end:
                retained = GenomicSegment(
                    coordinate,
                    gap_end,
                    INTRONIC_RIGHT_SEGMENT,
                    "intron",
                    _intron_source_id(exon, next_exon),
                )
                return [retained, *ordered_exons[index + 1 :]]
        else:
            gap_start, gap_end = next_exon.end + 1, exon.start - 1
            if gap_start <= coordinate <= gap_end:
                retained = GenomicSegment(
                    gap_start,
                    coordinate,
                    INTRONIC_LEFT_SEGMENT,
                    "intron",
                    _intron_source_id(next_exon, exon),
                )
                return [retained, *ordered_exons[index + 1 :]]
    return None


def reconstruct_transcript(
    model: TranscriptModel,
    intron_start_1based: int,
    intron_end_1based: int,
    fetch_sequence: Callable[[str, int, int], str],
) -> ReconstructionResult:
    """Build a reference-projected WT/MUT candidate transcript."""
    try:
        exons = _validated_exons(model)
    except ValueError as error:
        return ReconstructionResult(
            status=INVALID_PROJECTION_STATUS,
            note=str(error),
            wt_segments=(),
            mut_segments=(),
            wt_transcript_nt="",
            mut_transcript_nt="",
            mut_junction_offset0=None,
        )
    start = int(intron_start_1based)
    end = int(intron_end_1based)
    if start < 1 or end < start:
        raise ValueError("neo-SJ intron coordinates must be positive and ascending")
    topology = classify_kwok_topology(model, start, end)
    projection_context = projection_context_for_topology(topology.type)
    ordered_exons = _transcript_order(exons, model.strand)
    # SSNIP clips the features containing the REMOVED start/end bases. This
    # matters when a target exactly starts/ends at a feature edge: an empty
    # clipped piece is omitted, rather than retaining the adjacent full intron.
    features = list(exons)
    for left, right in zip(exons, exons[1:]):
        if left.end + 1 <= right.start - 1:
            features.append(
                GenomicSegment(
                    left.end + 1,
                    right.start - 1,
                    "intron",
                    "intron",
                    _intron_source_id(left, right),
                )
            )
    left_hits = [f for f in features if f.start <= start <= f.end]
    right_hits = [f for f in features if f.start <= end <= f.end]
    if len(left_hits) != 1 or len(right_hits) != 1:
        return ReconstructionResult(
            status=INVALID_PROJECTION_STATUS,
            note=(
                "neo-SJ donor or acceptor boundary cannot form a valid "
                "transcript-oriented reference projection"
            ),
            wt_segments=tuple(ordered_exons),
            mut_segments=(),
            wt_transcript_nt="",
            mut_transcript_nt="",
            mut_junction_offset0=None,
            projection_context=projection_context,
        )
    left_feature, right_feature = left_hits[0], right_hits[0]
    left_path = [e for e in exons if e.end < left_feature.start]
    right_path = [e for e in exons if e.start > right_feature.end]
    for feature, clip_start, clip_end, path, intron_label in (
        (left_feature, left_feature.start, start - 1, left_path, INTRONIC_LEFT_SEGMENT),
        (right_feature, end + 1, right_feature.end, right_path, INTRONIC_RIGHT_SEGMENT),
    ):
        if clip_start <= clip_end:
            path.append(
                GenomicSegment(
                    clip_start,
                    clip_end,
                    "exon_partial" if feature.feature == "exon" else intron_label,
                    feature.source_feature_type or feature.feature,
                    _source_feature_id(feature),
                )
            )
    left_path.sort(key=lambda e: e.start)
    right_path.sort(key=lambda e: e.start)
    prefix, suffix = (
        (left_path, right_path)
        if model.strand == "+"
        else (list(reversed(right_path)), list(reversed(left_path)))
    )
    # Preserve the existing segment identity convention for terminal exon pieces,
    # including a piece that happens to retain the entire boundary exon.
    if prefix and prefix[-1].source_feature_type == "exon":
        e = prefix[-1]
        prefix[-1] = GenomicSegment(e.start, e.end, "exon_partial", "exon", _source_feature_id(e))
    if suffix and suffix[0].source_feature_type == "exon":
        e = suffix[0]
        suffix[0] = GenomicSegment(e.start, e.end, "exon_partial", "exon", _source_feature_id(e))
    wt_nt = _assemble_segments(model, ordered_exons, fetch_sequence)
    prefix_nt = _assemble_segments(model, prefix, fetch_sequence)
    mut_segments = [*prefix, *suffix]
    mut_nt = prefix_nt + _assemble_segments(model, suffix, fetch_sequence)
    return ReconstructionResult(
        status=RECONSTRUCTED_STATUS,
        note="valid transcript-oriented donor/acceptor reference projection",
        wt_segments=tuple(ordered_exons),
        mut_segments=tuple(mut_segments),
        wt_transcript_nt=wt_nt,
        mut_transcript_nt=mut_nt,
        mut_junction_offset0=len(prefix_nt),
        projection_context=projection_context,
    )
