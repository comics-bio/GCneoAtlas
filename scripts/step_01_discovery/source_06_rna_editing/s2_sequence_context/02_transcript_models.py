# Biological logic | RNA editing | S2 Sequence reconstruction
# Rebuild the selected versioned CDS models from the pinned GTF and genomic FASTA in
# transcript order.
# Verify the WT translation against the reference protein before testing the editing
# substitution.
# A missing model or incompatible reference cannot be repaired by switching ENST.

"""Build exact GENCODE v49 CDS models for Editing S2 input transcripts."""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Mapping, Sequence

from Bio import SeqIO

# =============================================================================
# Parameters
# =============================================================================
ALLOWED_DNA = frozenset("ACGT")
ALLOWED_REFERENCE_AA = frozenset("ACDEFGHIKLMNPQRSTVWYUX")
# =============================================================================

CODON_TABLE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class TranscriptModel:
    """One complete protein-coding CDS in transcript 5-prime order."""

    transcript_id: str
    gene_id: str
    gene_symbol: str
    chromosome: str
    strand: str
    cds_segments: tuple[tuple[int, int], ...]
    cds_sequence: str
    protein_id: str
    reference_protein_sequence: str
    reference_protein_fasta: str
    wt_reference_translation_status: str
    cds_segments_1based_closed: str
    cds_fetch_intervals_0based_half_open: str
    sequence_order_rule: str


def reverse_complement(sequence: str) -> str:
    sequence = str(sequence).strip().upper()
    if set(sequence) - set("ACGTN"):
        raise ValueError(f"Invalid DNA sequence: {sequence}")
    return sequence.translate(COMPLEMENT)[::-1]


def translate_nt(sequence: str) -> str:
    sequence = str(sequence).strip().upper()
    if len(sequence) % 3:
        raise ValueError("Coding sequence length is not divisible by three")
    return "".join(
        CODON_TABLE.get(sequence[index : index + 3], "X") for index in range(0, len(sequence), 3)
    )


def canonical_grch38_contig(value: object) -> str:
    """Normalize bare primary contigs while preserving GRCh38 alt contigs."""
    text = str(value).strip()
    if not text:
        raise ValueError("GRCh38 contig is blank")
    if text.startswith("chr"):
        return text
    if text in {str(value) for value in range(1, 23)} | {"X", "Y"}:
        return f"chr{text}"
    if text in {"M", "MT"}:
        return "chrM"
    return text


def _gtf_attributes(text: str) -> dict[str, str]:
    return {key: value for key, value in re.findall(r'(\S+) "([^"]*)";', text)}


def _gtf_tags(text: str) -> tuple[str, ...]:
    return tuple(value for key, value in re.findall(r'(\S+) "([^"]*)";', text) if key == "tag")


def _partial_cds_status(tags: Sequence[str]) -> str:
    partial = {tag for tag in tags if tag in {"cds_start_NF", "cds_end_NF"}}
    if partial == {"cds_start_NF", "cds_end_NF"}:
        return "partial_cds_start_and_end"
    if partial == {"cds_start_NF"}:
        return "partial_cds_start"
    if partial == {"cds_end_NF"}:
        return "partial_cds_end"
    return ""


def expected_transcript_identities(
    events: Sequence[Mapping[str, object]],
) -> dict[str, tuple[str, str, str, str, str]]:
    """Resolve one immutable S1 identity per exact versioned transcript."""
    identities: dict[str, tuple[str, str, str, str, str]] = {}
    for event in events:
        transcript_id = str(event["transcript_id"])
        identity = (
            str(event["gene_id"]),
            str(event["gene_symbol"]),
            canonical_grch38_contig(event["chromosome"]),
            str(event["strand"]),
            str(event["protein_id"]),
        )
        previous = identities.setdefault(transcript_id, identity)
        if previous != identity:
            raise ValueError(
                f"S1 transcript has conflicting biological identities: "
                f"{transcript_id};{previous}!={identity}"
            )
    return identities


def load_reference_proteins(
    protein_fasta_path: Path,
    target_transcripts: set[str],
) -> dict[str, tuple[str, str, str]]:
    """Resolve one same-version GENCODE protein for each S1 transcript."""
    records: dict[str, list[tuple[str, str]]] = {}
    stable_targets = {transcript.split(".", 1)[0] for transcript in target_transcripts}
    opener = gzip.open if Path(protein_fasta_path).suffix == ".gz" else open
    with opener(protein_fasta_path, "rt", encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            tokens = record.id.split("|")
            transcript_ids = [token for token in tokens if token.startswith("ENST")]
            protein_ids = [token for token in tokens if token.startswith("ENSP")]
            if not transcript_ids or not protein_ids:
                continue
            transcript_id = transcript_ids[0]
            if transcript_id.split(".", 1)[0] not in stable_targets:
                continue
            protein_sequence = str(record.seq).strip().upper().removesuffix("*")
            if not protein_sequence or set(protein_sequence) - ALLOWED_REFERENCE_AA:
                raise ValueError(f"Invalid GENCODE protein sequence for {transcript_id}")
            records.setdefault(transcript_id, []).append((protein_ids[0], protein_sequence))

    resolved: dict[str, tuple[str, str, str]] = {}
    for transcript in sorted(target_transcripts):
        matches = records.get(transcript, [])
        status = "exact_versioned_enst"
        if not matches:
            stable = transcript.split(".", 1)[0]
            matches = [
                record
                for key, values in records.items()
                if key.split(".", 1)[0] == stable
                for record in values
            ]
            status = "unique_stable_enst_fallback"
        unique = sorted(set(matches))
        if len(unique) == 1:
            protein_id, protein_sequence = unique[0]
            resolved[transcript] = (protein_id, protein_sequence, status)
        elif len(unique) > 1:
            resolved[transcript] = ("", "", "ambiguous_reference_protein")
        else:
            resolved[transcript] = ("", "", "missing_reference_protein")
    return resolved


def _validate_cds_phase(
    transcript_id: str,
    ordered: Sequence[tuple[int, int, int]],
) -> None:
    cumulative_length = 0
    for start, end, observed_phase in ordered:
        expected_phase = (3 - cumulative_length % 3) % 3
        if observed_phase != expected_phase:
            raise ValueError(
                f"GENCODE CDS phase path is inconsistent for {transcript_id}: "
                f"{start}-{end};observed={observed_phase};expected={expected_phase}"
            )
        cumulative_length += end - start + 1


def load_transcript_models(
    gtf_path: Path,
    events: Sequence[Mapping[str, object]],
    fasta_fetcher: Callable[[str, int, int], str],
    protein_fasta_path: Path,
) -> tuple[list[TranscriptModel], list[dict[str, object]]]:
    """Build exactly the complete protein-coding transcripts admitted by S1."""
    expected = expected_transcript_identities(events)
    features: dict[str, dict[str, object]] = {}
    with Path(gtf_path).open("r", encoding="utf-8", errors="strict") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Malformed GTF row at {gtf_path}:{line_number}")
            if fields[2] != "CDS":
                continue
            attrs = _gtf_attributes(fields[8])
            transcript_id = attrs.get("transcript_id", "")
            if transcript_id not in expected:
                continue
            if attrs.get("transcript_type") != "protein_coding":
                raise ValueError(f"S1 transcript is not protein_coding in GENCODE: {transcript_id}")
            try:
                start, end = int(fields[3]), int(fields[4])
                phase = int(fields[7])
            except ValueError as error:
                raise ValueError(
                    f"Invalid CDS coordinate/phase at {gtf_path}:{line_number}"
                ) from error
            if start < 1 or end < start or fields[6] not in {"+", "-"} or phase not in {0, 1, 2}:
                raise ValueError(f"Invalid CDS geometry at {gtf_path}:{line_number}")

            identity = (
                attrs.get("gene_id", ""),
                attrs.get("gene_name", ""),
                canonical_grch38_contig(fields[0]),
                fields[6],
                attrs.get("protein_id", ""),
            )
            if identity != expected[transcript_id]:
                raise ValueError(
                    f"GENCODE/S1 transcript identity mismatch for {transcript_id}: "
                    f"gtf={identity};s1={expected[transcript_id]}"
                )
            item = features.setdefault(
                transcript_id,
                {
                    "identity": identity,
                    "segments": [],
                    "tags": set(),
                },
            )
            if item["identity"] != identity:
                raise ValueError(f"Inconsistent GENCODE CDS identity for {transcript_id}")
            segment = (start, end, phase)
            if segment in item["segments"]:
                raise ValueError(f"Duplicate GENCODE CDS segment for {transcript_id}: {segment}")
            item["segments"].append(segment)
            item["tags"].update(_gtf_tags(fields[8]))

    reference_proteins = load_reference_proteins(Path(protein_fasta_path), set(expected))
    models: list[TranscriptModel] = []
    audit: list[dict[str, object]] = []
    for transcript_id in sorted(expected):
        identity = expected[transcript_id]
        item = features.get(transcript_id)
        if item is None:
            audit.append(
                {
                    "transcript_id": transcript_id,
                    "status": "missing_gencode_cds",
                }
            )
            continue
        gene_id, gene_symbol, chromosome, strand, protein_id = identity
        raw_segments = list(item["segments"])
        ordered_with_phase = tuple(sorted(raw_segments, reverse=strand == "-"))
        _validate_cds_phase(transcript_id, ordered_with_phase)
        ordered = tuple((start, end) for start, end, _ in ordered_with_phase)
        fetched_segments = ordered
        chunks: list[str] = []
        for start, end in ordered:
            raw = str(fasta_fetcher(chromosome, start - 1, end)).upper()
            if len(raw) != end - start + 1:
                raise ValueError(
                    f"GRCh38 FASTA fetch length mismatch for {transcript_id}: "
                    f"{chromosome}:{start}-{end}"
                )
            chunks.append(reverse_complement(raw) if strand == "-" else raw)
        sequence = "".join(chunks)
        status = _partial_cds_status(item["tags"]) or "model_built"
        if status == "model_built":
            if not sequence:
                status = "empty_cds"
            elif set(sequence) - ALLOWED_DNA:
                status = "non_acgt_cds"
            elif len(sequence) % 3:
                status = "cds_length_not_multiple_of_three"

        if status == "model_built" and translate_nt(sequence).endswith("*"):
            start, end = ordered[-1]
            trimmed = (start, end - 3) if strand == "+" else (start + 3, end)
            if trimmed[0] > trimmed[1]:
                status = "cds_contains_only_terminal_stop"
            else:
                ordered = (*ordered[:-1], trimmed)
                sequence = sequence[:-3]
        raw_translation = translate_nt(sequence) if status == "model_built" else ""
        if status == "model_built" and "*" in raw_translation:
            status = "internal_stop_in_cds_translation"

        reference_protein_id = protein_id
        reference_protein = ""
        reference_status = "not_checked"
        if status == "model_built":
            fasta_protein_id, reference_protein, resolution_status = reference_proteins.get(
                transcript_id, ("", "", "missing_reference_protein")
            )
            reference_status = resolution_status
            if resolution_status in {
                "missing_reference_protein",
                "ambiguous_reference_protein",
            }:
                status = resolution_status
            elif protein_id and fasta_protein_id != protein_id:
                status = "gtf_fasta_protein_id_mismatch"
                reference_status = status
            elif raw_translation == reference_protein:
                reference_protein_id = fasta_protein_id
                reference_status = f"{resolution_status};exact_translation_match"
            elif (
                "non_ATG_start" in item["tags"]
                and len(raw_translation) == len(reference_protein)
                and raw_translation[1:] == reference_protein[1:]
            ):
                status = "non_atg_start_first_residue_mismatch"
                reference_status = (
                    f"{resolution_status};non_ATG_start_first_residue_mismatch_excluded"
                )
            else:
                status = "reference_protein_translation_mismatch"
                reference_status = f"{resolution_status};translation_mismatch"

        segment_trace = ";".join(f"{start}-{end}" for start, end in ordered)
        fetch_trace = ";".join(f"{start - 1}-{end}" for start, end in fetched_segments)
        audit.append(
            {
                "transcript_id": transcript_id,
                "gene_id": gene_id,
                "gene_symbol": gene_symbol,
                "chromosome": chromosome,
                "strand": strand,
                "cds_length_nt": len(sequence),
                "cds_segment_count": len(ordered),
                "coordinate_rule": "GTF_1based_closed_to_pysam_0based_half_open",
                "cds_segments_1based_closed": segment_trace,
                "cds_fetch_intervals_0based_half_open": fetch_trace,
                "sequence_order_rule": (
                    "transcript_5prime_to_3prime;"
                    "reverse_complement_each_negative_strand_segment;"
                    "trim_terminal_stop_codon_if_present"
                ),
                "reference_protein_id": reference_protein_id,
                "reference_protein_fasta": str(Path(protein_fasta_path)),
                "wt_reference_translation_status": reference_status,
                "status": status,
            }
        )
        if status == "model_built":
            models.append(
                TranscriptModel(
                    transcript_id=transcript_id,
                    gene_id=gene_id,
                    gene_symbol=gene_symbol,
                    chromosome=chromosome,
                    strand=strand,
                    cds_segments=ordered,
                    cds_sequence=sequence,
                    protein_id=reference_protein_id,
                    reference_protein_sequence=reference_protein or raw_translation,
                    reference_protein_fasta=str(Path(protein_fasta_path)),
                    wt_reference_translation_status=reference_status,
                    cds_segments_1based_closed=segment_trace,
                    cds_fetch_intervals_0based_half_open=fetch_trace,
                    sequence_order_rule=(
                        "transcript_5prime_to_3prime;"
                        "reverse_complement_each_negative_strand_segment;"
                        "trim_terminal_stop_codon_if_present"
                    ),
                )
            )
    return models, audit
