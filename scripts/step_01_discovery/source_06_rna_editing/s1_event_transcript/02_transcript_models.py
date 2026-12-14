# Biological logic | RNA editing | S1 Event and transcript interpretation
# Build strand-aware CDS models from GRCh38 sequence and GENCODE v49 features.
# Order coding segments in transcript direction and verify the translated WT sequence
# against its protein reference.
# Exon annotation alone cannot establish a valid coding model at the site.

"""Build strand-aware GENCODE v49 CDS models for admitted Editing sites."""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

# =============================================================================
# Parameters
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
ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
REFERENCE_AA = ALLOWED_AA | frozenset("UX")
# =============================================================================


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
    protein_id: str = ""
    reference_protein_sequence: str = ""
    reference_protein_fasta: str = ""
    wt_reference_translation_status: str = "not_checked"
    cds_segments_1based_closed: str = ""
    cds_fetch_intervals_0based_half_open: str = ""
    sequence_order_rule: str = "transcript_5prime_to_3prime"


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
    """Normalize bare primary contigs without corrupting GRCh38 alt contigs."""
    text = str(value).strip()
    if not text:
        raise ValueError("GRCh38 contig is blank")
    if text.startswith("chr"):
        return text
    if text in {str(number) for number in range(1, 23)} | {"X", "Y"}:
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


def load_reference_proteins(
    protein_fasta_path: Path,
    target_transcripts: set[str],
) -> dict[str, tuple[str, str, str]]:
    """Resolve one same-version GENCODE protein for each target transcript."""
    exact: dict[str, list[tuple[str, str]]] = {}
    stable_targets = {transcript.split(".", 1)[0] for transcript in target_transcripts}
    opener = gzip.open if Path(protein_fasta_path).suffix == ".gz" else open
    header = ""
    sequence: list[str] = []

    def retain(record_header: str, chunks: list[str]) -> None:
        if not record_header:
            return
        tokens = record_header.split()[0].split("|")
        transcript_ids = [token for token in tokens if token.startswith("ENST")]
        protein_ids = [token for token in tokens if token.startswith("ENSP")]
        if not transcript_ids or not protein_ids:
            return
        transcript_id = transcript_ids[0]
        if transcript_id.split(".", 1)[0] not in stable_targets:
            return
        protein_sequence = "".join(chunks).strip().upper().removesuffix("*")
        if not protein_sequence or set(protein_sequence) - REFERENCE_AA:
            raise ValueError(f"Invalid GENCODE protein sequence for {transcript_id}")
        exact.setdefault(transcript_id, []).append((protein_ids[0], protein_sequence))

    with opener(protein_fasta_path, "rt", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                retain(header, sequence)
                header, sequence = line[1:], []
            else:
                sequence.append(line)
        retain(header, sequence)

    resolved: dict[str, tuple[str, str, str]] = {}
    for transcript in sorted(target_transcripts):
        matches = exact.get(transcript, [])
        status = "exact_versioned_enst"
        if not matches:
            stable = transcript.split(".", 1)[0]
            matches = [
                record
                for key, values in exact.items()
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


def load_transcript_models(
    gtf_path: Path,
    target_sites: set[tuple[str, str, int]],
    fasta_fetcher,
    protein_fasta_path: Path | None = None,
) -> tuple[list[TranscriptModel], list[dict[str, object]]]:
    """Build every protein-coding GENCODE CDS overlapping an admitted site."""
    target_genes = {gene for gene, _, _ in target_sites}
    positions: dict[tuple[str, str], set[int]] = {}
    for gene, chromosome, position in target_sites:
        if not gene or not chromosome or int(position) < 1:
            raise ValueError(f"Invalid Editing target site: {(gene, chromosome, position)}")
        positions.setdefault((gene, chromosome), set()).add(int(position))

    features: dict[str, dict[str, object]] = {}
    with Path(gtf_path).open("r", encoding="utf-8", errors="strict") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Malformed GTF row width at {gtf_path}:{line_number}")
            if fields[2] != "CDS":
                continue
            attrs = _gtf_attributes(fields[8])
            gene = attrs.get("gene_name", "")
            if gene not in target_genes or attrs.get("transcript_type") != "protein_coding":
                continue
            transcript = attrs.get("transcript_id", "")
            if not transcript:
                raise ValueError(f"Target GENCODE CDS lacks transcript_id: {line_number}")
            start, end = int(fields[3]), int(fields[4])
            if start < 1 or end < start or fields[6] not in {"+", "-"}:
                raise ValueError(f"Invalid target GENCODE CDS interval: {line_number}")
            if fields[7] not in {"0", "1", "2"}:
                raise ValueError(f"Invalid target GENCODE CDS phase: {line_number}")
            item = features.setdefault(
                transcript,
                {
                    "gene_id": attrs.get("gene_id", ""),
                    "gene_symbol": gene,
                    "chromosome": fields[0],
                    "strand": fields[6],
                    "protein_id": attrs.get("protein_id", ""),
                    "segments": [],
                    "tags": set(),
                },
            )
            observed_identity = (
                str(item["gene_id"]),
                str(item["gene_symbol"]),
                str(item["chromosome"]),
                str(item["strand"]),
                str(item["protein_id"]),
            )
            current_identity = (
                attrs.get("gene_id", ""),
                gene,
                fields[0],
                fields[6],
                attrs.get("protein_id", ""),
            )
            if observed_identity != current_identity:
                raise ValueError(
                    f"Inconsistent GENCODE CDS identity for {transcript}: "
                    f"{observed_identity} != {current_identity}"
                )
            segment = (start, end)
            if segment in item["segments"]:
                raise ValueError(f"Duplicate GENCODE CDS segment for {transcript}: {segment}")
            item["segments"].append(segment)
            item["tags"].update(_gtf_tags(fields[8]))

    overlapping_transcripts = {
        transcript
        for transcript, item in features.items()
        if any(
            start <= position <= end
            for start, end in item["segments"]
            for position in positions.get(
                (str(item["gene_symbol"]), str(item["chromosome"])), set()
            )
        )
    }
    reference_target_transcripts = {
        transcript
        for transcript in overlapping_transcripts
        if not _partial_cds_status(features[transcript]["tags"])
    }
    reference_proteins = (
        load_reference_proteins(Path(protein_fasta_path), reference_target_transcripts)
        if protein_fasta_path is not None and reference_target_transcripts
        else {}
    )

    models: list[TranscriptModel] = []
    audit: list[dict[str, object]] = []
    for transcript in sorted(features):
        item = features[transcript]
        if transcript not in overlapping_transcripts:
            continue
        gene = str(item["gene_symbol"])
        chromosome = str(item["chromosome"])
        strand = str(item["strand"])
        ordered = tuple(sorted(item["segments"], reverse=strand == "-"))
        fetched_segments = ordered
        chunks = []
        for start, end in ordered:
            raw = str(fasta_fetcher(chromosome, start - 1, end)).upper()
            if len(raw) != end - start + 1:
                raise ValueError(
                    f"GENCODE CDS FASTA fetch length mismatch for {transcript}: "
                    f"{chromosome}:{start}-{end}"
                )
            chunks.append(reverse_complement(raw) if strand == "-" else raw)
        sequence = "".join(chunks)
        status = _partial_cds_status(item["tags"]) or "model_built"
        if status == "model_built":
            if not sequence:
                status = "empty_cds"
            elif set(sequence) - set("ACGT"):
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

        reference_protein_id = str(item["protein_id"])
        reference_protein = ""
        reference_status = "not_checked"
        if protein_fasta_path is not None and status == "model_built":
            fasta_protein_id, reference_protein, resolution_status = reference_proteins.get(
                transcript, ("", "", "missing_reference_protein")
            )
            reference_status = resolution_status
            if resolution_status in {
                "missing_reference_protein",
                "ambiguous_reference_protein",
            }:
                status = resolution_status
            elif reference_protein_id and fasta_protein_id != reference_protein_id:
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
        sequence_rule = (
            "transcript_5prime_to_3prime;"
            "reverse_complement_each_negative_strand_segment;"
            "trim_terminal_stop_codon_if_present"
        )
        audit.append(
            {
                "transcript_id": transcript,
                "gene_id": item["gene_id"],
                "gene_symbol": gene,
                "chromosome": chromosome,
                "strand": strand,
                "cds_length_nt": len(sequence),
                "cds_segment_count": len(ordered),
                "coordinate_rule": "GTF_1based_closed_to_pysam_0based_half_open",
                "cds_segments_1based_closed": segment_trace,
                "cds_fetch_intervals_0based_half_open": fetch_trace,
                "sequence_order_rule": sequence_rule,
                "reference_protein_id": reference_protein_id,
                "reference_protein_fasta": (
                    str(Path(protein_fasta_path)) if protein_fasta_path else ""
                ),
                "wt_reference_translation_status": reference_status,
                "status": status,
            }
        )
        if status == "model_built":
            models.append(
                TranscriptModel(
                    transcript_id=transcript,
                    gene_id=str(item["gene_id"]),
                    gene_symbol=gene,
                    chromosome=chromosome,
                    strand=strand,
                    cds_segments=ordered,
                    cds_sequence=sequence,
                    protein_id=reference_protein_id,
                    reference_protein_sequence=reference_protein or raw_translation,
                    reference_protein_fasta=(
                        str(Path(protein_fasta_path)) if protein_fasta_path else ""
                    ),
                    wt_reference_translation_status=reference_status,
                    cds_segments_1based_closed=segment_trace,
                    cds_fetch_intervals_0based_half_open=fetch_trace,
                    sequence_order_rule=sequence_rule,
                )
            )
    return models, audit
