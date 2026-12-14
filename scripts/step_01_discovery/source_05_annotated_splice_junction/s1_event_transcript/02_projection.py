#!/usr/bin/env python3
# Biological logic | Annotated splice junctions | S1 Event and transcript interpretation
# Confirm that consecutive exons of the same oriented transcript define both
# boundaries of the target intron.
# Assemble the native segment chain without introducing a novel splice or alternative ORF.
# Failure to recover the exact junction prevents a native projection.

"""Exact annotated junction validation and native transcript assembly."""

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
KWOK_TYPES = {"ANNOTATED_SJ"}
RECONSTRUCTED_STATUS = "reconstructed"
INVALID_PROJECTION_STATUS = "invalid_reference_projection"
NONADJACENT_SINGLE_SHARED_BOUNDARY_PROJECTION = "nonadjacent_single_shared_boundary_projection"
DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
PROJECTION_MODEL = "GENCODE_native_annotated_transcript"
JUNCTION_EVIDENCE = "short_read_split_reads_support_annotated_junction_coordinates"
REFERENCE_MODEL_EVIDENCE = "GENCODE_v49_gene_transcript_exon_CDS_phase"
PROJECTION_ASSUMPTION = "native_GENCODE_exon_chain_and_annotated_CDS"
PROJECTION_CONTEXT_BY_TOPOLOGY = {"ANNOTATED_SJ": "exact_annotated_junction_native_transcript"}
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
    """Map the annotated junction type to its native transcript context."""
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


def classify_kwok_topology(model, intron_start_1based, intron_end_1based):
    """Validate the native junction; the legacy column name is retained for joins."""
    exons = _validated_exons(model)
    target = (int(intron_start_1based), int(intron_end_1based))
    if not any((start, end) == target for start, end, _ in _canonical_introns(exons)):
        raise ValueError("transcript does not contain the exact annotated junction")
    return TopologyCall("ANNOTATED_SJ", "exact adjacent-exon junction in GENCODE", 0)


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


def reconstruct_transcript(
    model: TranscriptModel,
    intron_start_1based: int,
    intron_end_1based: int,
    fetch_sequence: Callable[[str, int, int], str],
) -> ReconstructionResult:
    """Assemble the unedited native exon chain and locate its target junction.

    WT/MUT field names are inherited interfaces. Both hold the same native
    transcript here; they do not describe a sequence mutation.
    """
    exons = _validated_exons(model)
    topology = classify_kwok_topology(model, intron_start_1based, intron_end_1based)
    left_index = next(
        index
        for start, end, index in _canonical_introns(exons)
        if (start, end) == (int(intron_start_1based), int(intron_end_1based))
    )
    ordered = _transcript_order(exons, model.strand)
    prefix = exons[: left_index + 1] if model.strand == "+" else exons[left_index + 1 :]
    sequence = _assemble_segments(model, ordered, fetch_sequence)
    return ReconstructionResult(
        status=RECONSTRUCTED_STATUS,
        note="native transcript; no coordinate editing or inferred exon insertion",
        wt_segments=tuple(ordered),
        mut_segments=tuple(ordered),
        wt_transcript_nt=sequence,
        mut_transcript_nt=sequence,
        mut_junction_offset0=sum(segment.length for segment in prefix),
        projection_context=projection_context_for_topology(topology.type),
    )
