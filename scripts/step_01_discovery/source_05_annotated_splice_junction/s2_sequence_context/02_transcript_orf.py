# Biological logic | Annotated splice junctions | S2 Sequence reconstruction
# Map annotated CDS coordinates onto the spliced transcript and evaluate translation and stop
# position relative to the exon junctions.
# The native carrier route uses the annotated start.
# Availability of alternative-start helpers does not authorize rescue of a noncoding carrier.

"""02: Transcript coordinates, annotated ORF translation, frame, and NMD logic."""

from __future__ import annotations

from dataclasses import dataclass
from importlib import import_module
from typing import Mapping

import pandas as pd
from Bio.Seq import Seq

_io = import_module("01_io")
require_columns = _io.require_columns


# ======================== PARAMETERS ========================
VALID_DNA = frozenset("ACGTN")
VALID_CODING_DNA = frozenset("ACGT")
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
START_CODON = "ATG"
TERMINAL_STOP = "*"
NMD_DISTANCE_THRESHOLD_NT = 50
KOZAK_UPSTREAM_NT = 6
ALTERNATIVE_START_RULE = "first_full_mut_supported_atg_else_first_atg"
# ============================================================


@dataclass(frozen=True)
class GenomicSegment:
    """One 1-based closed genomic segment in transcript order."""

    start: int
    end: int
    feature: str
    source_feature_type: str = ""
    source_feature_id: str = ""
    source_feature_number: str = ""

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass(frozen=True)
class TranscriptModel:
    """One versioned strand-specific transcript model."""

    transcript_id: str
    chromosome: str
    strand: str
    exons: tuple[GenomicSegment, ...]
    cds: tuple[GenomicSegment, ...]


@dataclass(frozen=True)
class TranscriptAnnotation:
    """Transcript model plus GTF gene and first-CDS phase metadata."""

    model: TranscriptModel
    gene_id: str
    gene_name: str
    first_cds_phase: int


@dataclass(frozen=True)
class OrfTranslation:
    """Translation anchored to the annotated CDS start."""

    status: str
    protein: str
    coding_nt: str
    annotated_cds_start0: int
    stop_codon_start0: int | None
    stop_codon_end0: int | None
    termination_status: str = "complete_stop"


@dataclass(frozen=True)
class NovelRegion:
    """A 0-based half-open novel amino-acid region or junction."""

    start0: int
    end0: int
    overlap_class: str


def translate_coding_nt(coding_nt: str) -> str:
    """Translate an unambiguous, stop-free coding sequence exactly."""
    normalized = str(coding_nt).upper()
    if len(normalized) % 3:
        raise ValueError("coding nucleotide sequence length must be divisible by 3")
    if set(normalized).difference(VALID_CODING_DNA):
        raise ValueError("coding nucleotide sequence must contain only A/C/G/T")
    translated = str(Seq(normalized).translate())
    if set(translated).difference(STANDARD_AMINO_ACIDS):
        raise ValueError(
            "coding nucleotide sequence must translate to standard amino acids without stop"
        )
    return translated


def kozak_annotation(transcript_nt: str, start0: int | None) -> dict[str, object]:
    """Describe -6..+4 around AUG; unknown bases are not weak evidence."""
    sequence = str(transcript_nt).upper()
    if start0 is None:
        return {
            "context": "",
            "minus3": "",
            "plus4": "",
            "strength": "not_evaluable",
            "upstream_atg_count": "",
        }
    start0 = int(start0)
    window = "".join(
        sequence[i] if 0 <= i < len(sequence) else "."
        for i in range(start0 - KOZAK_UPSTREAM_NT, start0 + 4)
    )
    minus3, plus4 = window[KOZAK_UPSTREAM_NT - 3], window[-1]
    if sequence[start0 : start0 + 3] != START_CODON:
        strength = "not_atg"
    elif minus3 not in VALID_CODING_DNA or plus4 not in VALID_CODING_DNA:
        strength = "not_evaluable"
    else:
        support = int(minus3 in "AG") + int(plus4 == "G")
        strength = ("weak", "moderate", "strong")[support]
    return {
        "context": window,
        "minus3": minus3,
        "plus4": plus4,
        "strength": strength,
        "upstream_atg_count": sum(
            sequence[i : i + 3] == START_CODON for i in range(max(0, start0))
        ),
    }


def alternative_atg_candidates(
    transcript_nt: str, search_start0: int = 0
) -> list[dict[str, object]]:
    """Audit every full-MUT ATG in all frames; select the agreed positional heuristic."""
    sequence = str(transcript_nt).upper()
    candidates = []
    for offset in range(int(search_start0), len(sequence) - 2):
        if sequence[offset : offset + 3] != START_CODON:
            continue
        annotation = kozak_annotation(sequence, offset)
        supported = annotation["minus3"] in {"A", "G"} or annotation["plus4"] == "G"
        candidates.append(
            {
                "start_candidate_rank": len(candidates) + 1,
                "candidate_start0": offset,
                **annotation,
                "kozak_supported": supported,
                "candidate_selected": False,
            }
        )
    supported = [row for row in candidates if row["kozak_supported"]]
    if candidates:
        selected = (supported or candidates)[0]
        selected["candidate_selected"] = True
        selected["selection_reason"] = (
            "first_full_mut_kozak_supported_atg"
            if supported
            else "first_full_mut_atg_no_supported_candidate"
        )
    for row in candidates:
        row.setdefault("selection_reason", "not_selected_by_positional_kozak_rule")
    return candidates


def translate_mutant_transcript(
    transcript_nt: str,
    annotated_cds_start0: int,
) -> OrfTranslation:
    """Translate from the annotated start through the first in-frame stop.

    Biopython translates the complete in-frame suffix once. This is equivalent
    to the former codon loop but avoids one Python/Biopython call per codon.
    Bases downstream of the first stop remain irrelevant to the annotated ORF.
    """
    sequence = str(transcript_nt).upper()
    start0 = int(annotated_cds_start0)
    if set(sequence).difference(VALID_DNA):
        raise ValueError("transcript sequence contains invalid bases")
    if start0 < 0 or start0 + 3 > len(sequence) or sequence[start0 : start0 + 3] != START_CODON:
        return OrfTranslation("start_codon_disrupted", "", "", start0, None, None, "not_translated")

    usable_length = ((len(sequence) - start0) // 3) * 3
    coding_frame = sequence[start0 : start0 + usable_length]
    translated_frame = str(Seq(coding_frame).translate())
    stop_index = translated_frame.find(TERMINAL_STOP)
    protein = translated_frame if stop_index < 0 else translated_frame[:stop_index]
    if set(protein).difference(STANDARD_AMINO_ACIDS):
        raise ValueError("translated ORF codon must contain only A/C/G/T")
    stop_start0 = None if stop_index < 0 else start0 + stop_index * 3
    coding_nt = coding_frame if stop_index < 0 else coding_frame[: stop_index * 3]
    return OrfTranslation(
        status="translated",
        protein=protein,
        coding_nt=coding_nt,
        annotated_cds_start0=start0,
        stop_codon_start0=stop_start0,
        stop_codon_end0=None if stop_start0 is None else stop_start0 + 3,
        termination_status=("complete_stop" if stop_start0 is not None else "nonstop_orf"),
    )


def wt_translation_parity(
    translation: OrfTranslation,
    reference_protein: str,
) -> str:
    """Compare WT translation exactly with the registered GENCODE protein."""
    if translation.status != "translated":
        return "wt_translation_not_evaluable"
    expected = str(reference_protein).strip().rstrip(TERMINAL_STOP)
    return "wt_translation_match" if translation.protein == expected else "wt_translation_mismatch"


def classify_genomic_event_region(
    donor_coordinate: int,
    acceptor_coordinate: int,
    cds_start_coordinate: int,
    cds_end_coordinate: int,
    strand: str,
) -> str:
    """Route splice anchors relative to the CDS in transcript orientation."""
    if strand not in {"+", "-"}:
        raise ValueError("transcript strand must be + or -")
    orient = (lambda value: int(value)) if strand == "+" else (lambda value: -int(value))
    event_start = min(orient(donor_coordinate), orient(acceptor_coordinate))
    event_end = max(orient(donor_coordinate), orient(acceptor_coordinate))
    cds_start = orient(cds_start_coordinate)
    cds_end = orient(cds_end_coordinate)
    if cds_start > cds_end:
        raise ValueError("annotated CDS coordinates are not in transcript order")
    if event_end <= cds_start:
        return "five_prime_utr_only_audit"
    if event_start >= cds_end:
        return "three_prime_utr_only_exclusion"
    return "cds_affected"


def resolve_event_region_with_translation(
    preliminary_region: str,
    proteins_differ: bool,
) -> str:
    """Admit post-CDS events that alter the translated stop or ORF extension."""
    region = str(preliminary_region)
    if region == "three_prime_utr_only_exclusion" and bool(proteins_differ):
        return "cds_affected"
    return region


def classify_nmd(
    ptc_stop_end0: int | None,
    last_exon_junction0: int | None,
    single_exon: bool,
    ptc_in_last_exon: bool = False,
) -> str:
    """Classify a premature stop using the mutant-structure 50-nt rule."""
    if ptc_stop_end0 is None:
        return "No_PTC"
    if single_exon:
        return "NMD_Escape_single_exon"
    if ptc_in_last_exon:
        return "NMD_Escape_last_exon"
    if last_exon_junction0 is None:
        raise ValueError("multi-exon NMD classification requires a last junction")
    if int(last_exon_junction0) - int(ptc_stop_end0) <= NMD_DISTANCE_THRESHOLD_NT:
        return "NMD_Escape_within_50nt"
    return "NMD_trigger"


def classify_nmd_for_mutant_structure(
    ptc_stop_end0: int | None,
    mutant_junction_offsets: tuple[int, ...] | list[int],
    ptc_stop_start0: int | None,
) -> tuple[str, int | None]:
    """Classify NMD from reconstructed mutant exon-junction structure."""
    junctions = tuple(sorted({int(offset) for offset in mutant_junction_offsets}))
    last_junction0 = max(junctions) if junctions else None
    ptc_in_last_exon = bool(
        ptc_stop_end0 is not None
        and last_junction0 is not None
        and ptc_stop_start0 is not None
        and int(ptc_stop_start0) >= last_junction0
    )
    return (
        classify_nmd(
            ptc_stop_end0,
            last_junction0,
            single_exon=not junctions,
            ptc_in_last_exon=ptc_in_last_exon,
        ),
        last_junction0,
    )


def premature_stop_end0(
    wt_translation: OrfTranslation,
    mut_translation: OrfTranslation,
    wt_stop_locus: tuple[int, ...] | None,
    mut_stop_locus: tuple[int, ...] | None,
    mut_stop_reference_offset0: int | None = None,
) -> int | None:
    """Return mutant PTC end, excluding the reference or downstream stop."""
    if mut_translation.stop_codon_end0 is None or mut_stop_locus is None:
        return None
    if mut_stop_locus == wt_stop_locus:
        return None
    if mut_stop_reference_offset0 is not None and wt_translation.stop_codon_start0 is not None:
        if mut_stop_reference_offset0 >= wt_translation.stop_codon_start0:
            return None
        return mut_translation.stop_codon_end0
    return mut_translation.stop_codon_end0


def derive_novel_region(
    wt_protein: str,
    mut_protein: str,
    frame_preserved: bool,
) -> NovelRegion:
    """Locate a mutant AA interval or an in-frame deletion junction."""
    wt = str(wt_protein)
    mut = str(mut_protein)
    prefix = 0
    while prefix < min(len(wt), len(mut)) and wt[prefix] == mut[prefix]:
        prefix += 1
    if not frame_preserved:
        return NovelRegion(prefix, len(mut), "frameshift_neoorf")
    suffix = 0
    maximum_suffix = min(len(wt) - prefix, len(mut) - prefix)
    while suffix < maximum_suffix and wt[-suffix - 1] == mut[-suffix - 1]:
        suffix += 1
    mutant_end0 = len(mut) - suffix
    if mutant_end0 == prefix:
        return NovelRegion(prefix, prefix, "in_frame_novel_junction")
    return NovelRegion(prefix, mutant_end0, "in_frame_novel_aa")


def transcript_order(
    segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    strand: str,
) -> list[GenomicSegment]:
    """Return genomic segments in transcript 5-prime to 3-prime order."""
    return sorted(segments, key=lambda segment: segment.start, reverse=strand == "-")


def transcript_offset_for_genomic_coordinate(
    segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    coordinate: int,
    strand: str,
) -> int | None:
    """Map one genomic base to a 0-based transcript nucleotide offset."""
    offset0 = 0
    for segment in segments:
        if segment.start <= coordinate <= segment.end:
            return (
                offset0 + coordinate - segment.start
                if strand == "+"
                else offset0 + segment.end - coordinate
            )
        offset0 += segment.length
    return None


def genomic_coordinate_for_transcript_offset(
    segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    offset0: int,
    strand: str,
) -> int | None:
    """Map one 0-based transcript nucleotide offset back to the genome."""
    remaining = int(offset0)
    if remaining < 0:
        return None
    for segment in segments:
        if remaining < segment.length:
            return segment.start + remaining if strand == "+" else segment.end - remaining
        remaining -= segment.length
    return None


def _first_shared_coordinate_at_or_after_mutant_offset(
    wt_segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    mut_segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    strand: str,
    minimum_mutant_offset0: int,
) -> int | None:
    """Return the first post-junction MUT base also present on the WT path."""
    minimum = int(minimum_mutant_offset0)
    if minimum < 0:
        raise ValueError("minimum mutant transcript offset must be nonnegative")
    candidates: list[tuple[int, int]] = []
    for mut_segment in mut_segments:
        for wt_segment in wt_segments:
            overlap_start = max(mut_segment.start, wt_segment.start)
            overlap_end = min(mut_segment.end, wt_segment.end)
            if overlap_start > overlap_end:
                continue
            first_coordinate = overlap_start if strand == "+" else overlap_end
            last_coordinate = overlap_end if strand == "+" else overlap_start
            first_offset = transcript_offset_for_genomic_coordinate(
                mut_segments, first_coordinate, strand
            )
            last_offset = transcript_offset_for_genomic_coordinate(
                mut_segments, last_coordinate, strand
            )
            if first_offset is None or last_offset is None:
                continue
            interval_start = min(first_offset, last_offset)
            interval_end = max(first_offset, last_offset)
            if interval_end < minimum:
                continue
            candidate_offset = max(interval_start, minimum)
            candidate_coordinate = genomic_coordinate_for_transcript_offset(
                mut_segments, candidate_offset, strand
            )
            if (
                candidate_coordinate is not None
                and overlap_start <= candidate_coordinate <= overlap_end
            ):
                candidates.append((candidate_offset, candidate_coordinate))
    return min(candidates)[1] if candidates else None


def cds_path_length_delta(
    wt_translation: OrfTranslation,
    mut_translation: OrfTranslation,
    wt_segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    mut_segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    strand: str,
    wt_cds_start0: int,
    mut_cds_start0: int,
    mut_junction_offset0: int,
    annotated_cds_end_coordinate: int,
    alternative_start: bool = False,
) -> int:
    """Return splice-induced CDS path delta, never full-transcript delta."""
    if wt_translation.status != "translated" or mut_translation.status != "translated":
        raise ValueError("CDS frame requires translated WT and MUT ORFs")
    if translate_coding_nt(wt_translation.coding_nt) != wt_translation.protein:
        raise ValueError("WT coding-NT to amino-acid reverse validation failed")
    if translate_coding_nt(mut_translation.coding_nt) != mut_translation.protein:
        raise ValueError("MUT coding-NT to amino-acid reverse validation failed")

    anchor = int(annotated_cds_end_coordinate)
    wt_anchor0 = transcript_offset_for_genomic_coordinate(wt_segments, anchor, strand)
    mut_anchor0 = transcript_offset_for_genomic_coordinate(mut_segments, anchor, strand)
    if (
        wt_anchor0 is None
        or mut_anchor0 is None
        or (alternative_start and mut_anchor0 < max(mut_cds_start0, mut_junction_offset0))
    ):
        anchor = _first_shared_coordinate_at_or_after_mutant_offset(
            wt_segments,
            mut_segments,
            strand,
            max(mut_junction_offset0, mut_cds_start0)
            if alternative_start
            else mut_junction_offset0,
        )
        if anchor is None:
            raise ValueError("no shared downstream anchor is available for CDS frame")
        wt_anchor0 = transcript_offset_for_genomic_coordinate(wt_segments, anchor, strand)
        mut_anchor0 = transcript_offset_for_genomic_coordinate(mut_segments, anchor, strand)
    if wt_anchor0 is None or mut_anchor0 is None:
        raise ValueError("CDS frame anchor does not map to both transcript paths")
    wt_path_length = int(wt_anchor0) - int(wt_cds_start0) + 1
    mut_path_length = int(mut_anchor0) - int(mut_cds_start0) + 1
    if wt_path_length <= 0 or mut_path_length <= 0:
        raise ValueError("CDS frame anchor must lie downstream of both CDS starts")
    return mut_path_length - wt_path_length


def classify_cds_frame_status(
    wt_translation: OrfTranslation,
    mut_translation: OrfTranslation,
    wt_segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    mut_segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    strand: str,
    wt_cds_start0: int,
    mut_cds_start0: int,
    mut_junction_offset0: int,
    annotated_cds_end_coordinate: int,
    alternative_start: bool = False,
) -> str:
    """Classify frame from CDS path delta with independent NT-AA QC."""
    delta = cds_path_length_delta(
        wt_translation,
        mut_translation,
        wt_segments,
        mut_segments,
        strand,
        wt_cds_start0,
        mut_cds_start0,
        mut_junction_offset0,
        annotated_cds_end_coordinate,
        alternative_start,
    )
    return "in_frame" if delta % 3 == 0 else "frameshift"


def stop_genomic_trace(
    segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    stop_start0: int | None,
    strand: str,
) -> tuple[int, ...] | None:
    """Return transcript-ordered genomic bases of one stop codon."""
    if stop_start0 is None:
        return None
    coordinates = tuple(
        genomic_coordinate_for_transcript_offset(segments, stop_start0 + index, strand)
        for index in range(3)
    )
    if any(coordinate is None for coordinate in coordinates):
        return None
    return tuple(int(coordinate) for coordinate in coordinates)


def mutant_exon_junction_offsets(
    segments: tuple[GenomicSegment, ...] | list[GenomicSegment],
    strand: str,
    novel_junction_offset0: int | None,
) -> tuple[int, ...]:
    """Return canonical and novel splice boundaries in mutant transcript space."""
    junctions: set[int] = set()
    cumulative = 0
    ordered = list(segments)
    for left, right in zip(ordered, ordered[1:], strict=False):
        cumulative += left.length
        contiguous = left.end + 1 == right.start if strand == "+" else left.start - 1 == right.end
        if not contiguous:
            junctions.add(cumulative)
    if novel_junction_offset0 is not None:
        junctions.add(int(novel_junction_offset0))
    return tuple(sorted(offset for offset in junctions if offset > 0))


def _gtf_feature_id(transcript_id: str, feature_type: str, row: object) -> str:
    exon_number = str(getattr(row, "exon_number", "")).strip()
    if exon_number.lower() in {"", ".", "nan", "none"}:
        exon_number = "unassigned"
    return (
        f"{transcript_id}:{feature_type}:{exon_number}:"
        f"{int(getattr(row, 'start'))}-{int(getattr(row, 'end'))}"
    )


def build_transcript_annotations(
    feature_index: pd.DataFrame,
) -> dict[str, TranscriptAnnotation]:
    """Build versioned protein-coding transcript models from the S0 index."""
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
    require_columns(feature_index, required, "S0 protein-coding feature index")
    annotations: dict[str, TranscriptAnnotation] = {}
    for transcript_id, rows in feature_index.groupby("transcript_id", sort=True):
        transcript_rows = rows.loc[rows["feature"].eq("transcript")]
        exon_rows = rows.loc[rows["feature"].eq("exon")].copy()
        cds_rows = rows.loc[rows["feature"].eq("CDS")].copy()
        if transcript_rows.empty or exon_rows.empty or cds_rows.empty:
            continue
        chromosome_values = set(rows["chromosome"].astype(str))
        strand_values = set(rows["strand"].astype(str))
        gene_values = set(rows["gene_id"].astype(str))
        if not (len(chromosome_values) == len(strand_values) == len(gene_values) == 1):
            continue
        chromosome = next(iter(chromosome_values))
        strand = next(iter(strand_values))
        gene_id = next(iter(gene_values))
        if strand not in {"+", "-"}:
            continue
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
        if any(segment.length <= 0 for segment in (*exons, *cds)):
            continue
        ordered_cds_rows = cds_rows.sort_values(
            ["start", "end"], ascending=strand == "+", kind="stable"
        )
        first_phase_text = str(ordered_cds_rows.iloc[0]["phase"])
        if first_phase_text not in {"0", "1", "2"}:
            continue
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
        )
    return annotations


def cds_bounds(
    annotation: TranscriptAnnotation,
    ordered_exons: list[GenomicSegment],
) -> tuple[int, int, int]:
    """Return annotated CDS start coordinate and WT transcript bounds."""
    ordered_cds = transcript_order(annotation.model.cds, annotation.model.strand)
    first = ordered_cds[0]
    last = ordered_cds[-1]
    if annotation.model.strand == "+":
        start_coordinate = first.start + annotation.first_cds_phase
        end_coordinate = last.end
    else:
        start_coordinate = first.end - annotation.first_cds_phase
        end_coordinate = last.start
    cds_start0 = transcript_offset_for_genomic_coordinate(
        ordered_exons, start_coordinate, annotation.model.strand
    )
    cds_last_base0 = transcript_offset_for_genomic_coordinate(
        ordered_exons, end_coordinate, annotation.model.strand
    )
    if cds_start0 is None or cds_last_base0 is None:
        raise ValueError("annotated CDS does not map to transcript exons")
    return start_coordinate, cds_start0, cds_last_base0 + 1


def reference_protein_for_transcript(
    reference_proteins: Mapping[str, str],
    transcript_id: str,
) -> str | None:
    """Resolve translation by exact versioned ID, then versionless ID."""
    return reference_proteins.get(transcript_id) or reference_proteins.get(
        transcript_id.split(".", 1)[0]
    )
