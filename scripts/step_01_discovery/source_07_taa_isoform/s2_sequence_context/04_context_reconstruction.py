# Biological logic | Tumor-associated isoforms | S2 Sequence reconstruction
# Reconstruct the native coding sequence from oriented GTF segments and matching
# genomic sequence.
# Compare it with the transcript, CDS and protein references and exclude partial or
# inconsistent coding models.
# Preserve the source or comparator role on each validated context.

"""Reconstruct TAA CDS/protein contexts from exact GENCODE v49 records."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

from Bio import SeqIO
from Bio.Seq import Seq
from pyfaidx import Fasta

VERSIONED_ENSP_PATTERN = re.compile(r"^ENSP[0-9]+\.[0-9]+$")
AMINO_ACID_PATTERN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
REFERENCE_ANNOTATION_VERSION = "GENCODE_v49"
CONTEXT_TYPE = "taa_transcript_isoform"
PROJECTION_MODEL = "exact_versioned_gencode_transcript"
COORDINATE_RULE = "GTF_1based_closed_to_FASTA_0based_half_open"
MAX_UNINDEXED_FASTA_BYTES = 10 * 1024 * 1024


@dataclass(frozen=True)
class IsoformContext:
    event_id: str
    transcript_id: str
    transcript_symbol: str
    gene_id: str
    gene_symbol: str
    protein_id: str
    transcript_role: str
    cds_nt: str
    protein_sequence: str
    translation_status: str
    strand: str
    seqid: str
    tags: tuple[str, ...]
    cds_intervals_1based_closed: tuple[str, ...]
    genome_fetch_intervals_0based_half_open: tuple[str, ...]
    cds_phases: tuple[int, ...]
    cds_completeness_status: str = "complete"
    transcript_round_trip_status: str = "exact_cds_within_same_version_transcript"
    cds_round_trip_status: str = "exact_genome_assembled_cds_matches_registered_cds"


def _versioned_id(title: str, prefix: str) -> str:
    matches = sorted(set(re.findall(rf"{prefix}[0-9]+\.[0-9]+", title)))
    return matches[0] if len(matches) == 1 else ""


def load_fasta_by_transcript(path: Path, requested: set[str]) -> dict[str, str]:
    """Load requested exact ENST records with Biopython FASTA parsing."""
    source = Path(path)
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty FASTA: {source}")
    output: dict[str, str] = {}
    with source.open("r", encoding="ascii") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            transcript_id = _versioned_id(record.description, "ENST")
            if transcript_id not in requested:
                continue
            sequence = str(record.seq).upper().rstrip("*")
            previous = output.setdefault(transcript_id, sequence)
            if previous != sequence:
                raise ValueError(f"Conflicting FASTA sequence for {transcript_id}: {source}")
    return output


def load_protein_fasta_by_transcript(
    path: Path, requested: set[str], registry: Mapping[str, object]
) -> dict[str, str]:
    """Load proteins only when FASTA ENST/ENSP both match the GTF model."""
    source = Path(path)
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty protein FASTA: {source}")
    output: dict[str, str] = {}
    with source.open("r", encoding="ascii") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            transcript_id = _versioned_id(record.description, "ENST")
            if transcript_id not in requested:
                continue
            protein_id = _versioned_id(record.description, "ENSP")
            metadata = registry.get(transcript_id)
            if metadata is None or not getattr(metadata, "protein_id"):
                raise ValueError(f"GTF protein_id missing for {transcript_id}")
            if not VERSIONED_ENSP_PATTERN.fullmatch(protein_id):
                raise ValueError(f"Versioned protein ID missing for {transcript_id}")
            if protein_id != getattr(metadata, "protein_id"):
                raise ValueError(
                    f"GENCODE protein header/GTF protein_id mismatch for {transcript_id}: "
                    f"observed={protein_id};expected={getattr(metadata, 'protein_id')}"
                )
            sequence = str(record.seq).upper().rstrip("*")
            previous = output.setdefault(transcript_id, sequence)
            if previous != sequence:
                raise ValueError(
                    f"Conflicting protein FASTA sequence for {transcript_id}: {source}"
                )
    return output


def _validate_cds_features(features: Sequence[object]) -> tuple[object, ...]:
    if not features:
        raise ValueError("no_cds_features")
    strands = {getattr(feature, "strand") for feature in features}
    seqids = {getattr(feature, "seqid") for feature in features}
    if len(strands) != 1 or not strands.issubset({"+", "-"}):
        raise ValueError("cds_features_do_not_share_one_valid_strand")
    if len(seqids) != 1:
        raise ValueError("cds_features_do_not_share_one_chromosome")
    strand = next(iter(strands))
    ordered = tuple(
        sorted(
            features,
            key=lambda feature: (
                getattr(feature, "start_1based"),
                getattr(feature, "end_1based"),
            ),
            reverse=strand == "-",
        )
    )
    cumulative_length = 0
    previous: object | None = None
    for index, feature in enumerate(ordered):
        start = int(getattr(feature, "start_1based"))
        end = int(getattr(feature, "end_1based"))
        phase = int(getattr(feature, "phase"))
        if start < 1 or end < start:
            raise ValueError("invalid_cds_coordinates")
        if previous is not None:
            previous_start = int(getattr(previous, "start_1based"))
            previous_end = int(getattr(previous, "end_1based"))
            if max(start, previous_start) <= min(end, previous_end):
                raise ValueError("overlapping_cds_features")
        if phase not in {0, 1, 2}:
            raise ValueError("invalid_gtf_cds_phase")
        expected_phase = 0 if index == 0 else (3 - cumulative_length % 3) % 3
        if phase != expected_phase:
            raise ValueError("gtf_cds_phase_inconsistent_with_assembled_frame")
        cumulative_length += end - start + 1
        previous = feature
    return ordered


class GenomeFasta:
    """Read an indexed reference with pyfaidx; allow small test FASTA fallback."""

    def __init__(self, fasta_path: Path):
        self.fasta_path = Path(fasta_path)
        self.indexed: Fasta | None = None
        self.small_sequences: dict[str, str] = {}

    def __enter__(self) -> "GenomeFasta":
        if not self.fasta_path.is_file() or self.fasta_path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty genome FASTA: {self.fasta_path}")
        index_path = Path(str(self.fasta_path) + ".fai")
        if index_path.is_file() and index_path.stat().st_size > 0:
            self.indexed = Fasta(
                str(self.fasta_path),
                indexname=str(index_path),
                as_raw=True,
                strict_bounds=True,
                sequence_always_upper=True,
                rebuild=False,
                build_index=False,
            )
            return self
        if self.fasta_path.stat().st_size > MAX_UNINDEXED_FASTA_BYTES:
            raise FileNotFoundError(f"Missing genome FASTA index: {index_path}")
        with self.fasta_path.open("r", encoding="ascii") as handle:
            for record in SeqIO.parse(handle, "fasta"):
                seqid = record.id
                if not seqid or seqid in self.small_sequences:
                    raise ValueError(f"Duplicate or blank genome FASTA sequence: {seqid}")
                self.small_sequences[seqid] = str(record.seq).upper()
        if not self.small_sequences:
            raise ValueError(f"Genome FASTA contains no sequences: {self.fasta_path}")
        return self

    def fetch(self, seqid: str, start0: int, end0: int) -> str:
        if start0 < 0 or end0 < start0:
            raise ValueError("FASTA fetch coordinates are invalid")
        if self.indexed is not None:
            if seqid not in self.indexed:
                raise KeyError(f"FASTA sequence not indexed: {seqid}")
            if end0 > len(self.indexed[seqid]):
                raise ValueError("FASTA fetch coordinates are outside indexed sequence")
            return str(self.indexed[seqid][start0:end0]).upper()
        if seqid not in self.small_sequences:
            raise KeyError(f"FASTA sequence not found: {seqid}")
        sequence = self.small_sequences[seqid]
        if end0 > len(sequence):
            raise ValueError("FASTA fetch coordinates are outside sequence")
        return sequence[start0:end0]

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        if self.indexed is not None:
            self.indexed.close()


def assemble_cds(fasta: GenomeFasta, features: Sequence[object]) -> str:
    """Assemble GTF CDS segments in transcript order after explicit phase QC."""
    ordered = _validate_cds_features(features)
    strand = str(getattr(ordered[0], "strand"))
    chunks: list[str] = []
    for feature in ordered:
        start = int(getattr(feature, "start_1based"))
        end = int(getattr(feature, "end_1based"))
        sequence = fasta.fetch(str(getattr(feature, "seqid")), start - 1, end)
        if len(sequence) != end - start + 1:
            raise ValueError("cds_fasta_fetch_length_mismatch")
        chunks.append(
            str(Seq(sequence).reverse_complement()).upper() if strand == "-" else sequence.upper()
        )
    return "".join(chunks)


def translate_cds(
    cds_nt: object, *, force_start_methionine: bool = False, mitochondrial: bool = False
) -> str:
    """Translate exact CDS using the standard or vertebrate mitochondrial code."""
    sequence = str(cds_nt or "").upper()
    if not sequence or set(sequence) - set("ACGT"):
        raise ValueError("CDS contains blank or non-ACGT sequence")
    if len(sequence) % 3:
        raise ValueError("CDS length is not divisible by three")
    translated = str(Seq(sequence).translate(table=2 if mitochondrial else 1))
    if force_start_methionine and translated:
        translated = "M" + translated[1:]
    return translated


def validate_reference_translation(
    cds_nt: str, reference_protein: str, tags: Sequence[str], seqid: str
) -> tuple[str, str]:
    """Require exact protein identity, allowing only GENCODE non-ATG starts."""
    reference = str(reference_protein).upper().rstrip("*")
    mitochondrial = seqid in {"chrM", "MT", "M"}
    translated = translate_cds(cds_nt, mitochondrial=mitochondrial).rstrip("*")
    if "*" in translated:
        raise ValueError("Internal stop codon in TAA source isoform")
    if translated == reference:
        return reference, "exact_gencode_cds_protein_round_trip"
    forced = translate_cds(
        cds_nt,
        force_start_methionine="non_ATG_start" in tags,
        mitochondrial=mitochondrial,
    ).rstrip("*")
    if "non_ATG_start" in tags and forced == reference:
        return reference, "gencode_non_atg_first_residue_exception"
    raise ValueError("TAA CDS translation mismatches same-version GENCODE protein")


def build_isoform_contexts(
    event_transcript_rows: Sequence[Mapping[str, object]],
    registry: Mapping[str, object],
    transcript_fasta: Path,
    cds_fasta: Path,
    protein_fasta: Path,
    genome_fasta: Path,
) -> tuple[list[IsoformContext], list[dict[str, object]]]:
    """Reconstruct exact genome/CDS/protein contexts and retain all exclusions."""
    requested = {str(row["transcript_id"]) for row in event_transcript_rows}
    transcripts = load_fasta_by_transcript(Path(transcript_fasta), requested)
    cds = load_fasta_by_transcript(Path(cds_fasta), requested)
    proteins = load_protein_fasta_by_transcript(Path(protein_fasta), requested, registry)
    contexts: list[IsoformContext] = []
    exclusions: list[dict[str, object]] = []
    with GenomeFasta(Path(genome_fasta)) as genome:
        for row in event_transcript_rows:
            transcript_id = str(row["transcript_id"])
            metadata = registry.get(transcript_id)
            reason = ""
            try:
                if metadata is None:
                    raise ValueError("transcript_metadata_missing")
                partial_flags = tuple(getattr(metadata, "partial_cds_flags"))
                if partial_flags:
                    raise ValueError("partial_cds_annotation")
                ordered = _validate_cds_features(getattr(metadata, "cds_features"))
                assembled_cds = assemble_cds(genome, ordered)
                if len(assembled_cds) != int(getattr(metadata, "cds_length_nt")):
                    raise ValueError("gtf_cds_length_mismatch")
                if transcript_id not in transcripts:
                    raise ValueError("exact_versioned_transcript_sequence_missing")
                transcript_occurrences = transcripts[transcript_id].count(assembled_cds)
                if transcript_occurrences == 0:
                    raise ValueError("transcript_round_trip_mismatch")
                if transcript_occurrences > 1:
                    raise ValueError("cds_occurs_multiple_times_in_transcript")
                if transcript_id not in cds:
                    raise ValueError("exact_versioned_cds_missing")
                if assembled_cds != cds[transcript_id]:
                    raise ValueError("cds_round_trip_mismatch")
                if transcript_id not in proteins:
                    raise ValueError("exact_versioned_protein_missing")
                protein, status = validate_reference_translation(
                    assembled_cds,
                    proteins[transcript_id],
                    tuple(getattr(metadata, "tags")),
                    str(getattr(metadata, "seqid")),
                )
                if not AMINO_ACID_PATTERN.fullmatch(protein):
                    raise ValueError("reference_protein_contains_illegal_amino_acid")
                contexts.append(
                    IsoformContext(
                        event_id=str(row["event_id"]),
                        transcript_id=transcript_id,
                        transcript_symbol=str(getattr(metadata, "transcript_symbol")),
                        gene_id=str(getattr(metadata, "gene_id")),
                        gene_symbol=str(getattr(metadata, "gene_symbol")),
                        protein_id=str(getattr(metadata, "protein_id")),
                        transcript_role=str(row["transcript_selection"]),
                        cds_nt=assembled_cds,
                        protein_sequence=protein,
                        translation_status=status,
                        strand=str(getattr(metadata, "strand")),
                        seqid=str(getattr(metadata, "seqid")),
                        tags=tuple(getattr(metadata, "tags")),
                        cds_intervals_1based_closed=tuple(
                            f"{getattr(feature, 'seqid')}:"
                            f"{getattr(feature, 'start_1based')}-"
                            f"{getattr(feature, 'end_1based')}:"
                            f"{getattr(feature, 'strand')}"
                            for feature in ordered
                        ),
                        genome_fetch_intervals_0based_half_open=tuple(
                            f"{getattr(feature, 'seqid')}:"
                            f"{int(getattr(feature, 'start_1based')) - 1}-"
                            f"{getattr(feature, 'end_1based')}"
                            for feature in ordered
                        ),
                        cds_phases=tuple(int(getattr(feature, "phase")) for feature in ordered),
                    )
                )
            except (KeyError, ValueError) as error:
                reason = str(error)
            if reason:
                tags = tuple(getattr(metadata, "tags")) if metadata else ()
                partial_flags = tuple(getattr(metadata, "partial_cds_flags")) if metadata else ()
                exclusions.append(
                    {
                        "source_id": "TAA",
                        "event_id": str(row["event_id"]),
                        "transcript_id": transcript_id,
                        "projection_model": PROJECTION_MODEL,
                        "gtf_tags": ";".join(tags),
                        "partial_cds_flags": ";".join(partial_flags),
                        "cds_completeness_status": ("partial" if partial_flags else "complete"),
                        "failed_step": "S2_sequence_context",
                        "qc_reason": reason,
                    }
                )
    return contexts, exclusions


def context_to_row(context: IsoformContext) -> dict[str, object]:
    protein_length = len(context.protein_sequence)
    return {
        "source_id": "TAA",
        "event_id": context.event_id,
        "transcript_id": context.transcript_id,
        "transcript_symbol": context.transcript_symbol,
        "gene_id": context.gene_id,
        "gene_symbol": context.gene_symbol,
        "protein_id": context.protein_id,
        "chromosome": context.seqid,
        "strand": context.strand,
        "context_type": CONTEXT_TYPE,
        "projection_model": PROJECTION_MODEL,
        "reading_frame": 0,
        "orf_start_aa_1based": 1,
        "orf_end_aa_1based": protein_length,
        "isoform_cds_nt": context.cds_nt,
        "isoform_protein_sequence": context.protein_sequence,
        "cds_length_nt": len(context.cds_nt),
        "cds_segment_count": len(context.cds_intervals_1based_closed),
        "gtf_tags": ";".join(context.tags),
        "partial_cds_flags": "",
        "cds_completeness_status": context.cds_completeness_status,
        "gtf_cds_intervals_1based_closed": ";".join(context.cds_intervals_1based_closed),
        "genome_fetch_intervals_0based_half_open": ";".join(
            context.genome_fetch_intervals_0based_half_open
        ),
        "gtf_phase_audit": ";".join(str(phase) for phase in context.cds_phases),
        "coordinate_rule": COORDINATE_RULE,
        "coordinate_system": COORDINATE_RULE,
        "transcript_round_trip_status": context.transcript_round_trip_status,
        "cds_round_trip_status": context.cds_round_trip_status,
        "transcript_selection": context.transcript_role,
        "sequence_reconstruction_status": context.translation_status,
        "reference_annotation_version": REFERENCE_ANNOTATION_VERSION,
        "sequence_sha256": "not_computed",
    }
