# Biological logic | Tumor-associated isoforms | S1 Event and transcript interpretation
# Extract transcript identity, gene assignment, biotype and coding features from the v49 GTF.
# Use the explicit parent gene to define the comparison set.
# Similar gene symbols cannot justify pooling transcripts from different loci.

"""Parse the GENCODE v49 transcript metadata required by TAA S1."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence


VERSIONED_ENST_PATTERN = re.compile(r"^ENST[0-9]+\.[0-9]+$")


@dataclass(frozen=True)
class TranscriptMetadata:
    transcript_id: str
    transcript_id_base: str
    transcript_symbol: str
    gene_id: str
    gene_symbol: str
    transcript_type: str
    protein_id: str
    strand: str
    seqid: str
    cds_length_nt: int


def parse_gtf_attributes(text: str) -> dict[str, list[str]]:
    attributes: dict[str, list[str]] = {}
    for key, value in re.findall(r'([^;\s]+)\s+"([^"]*)"\s*;', text):
        attributes.setdefault(key, []).append(value)
    return attributes


def _first(attributes: Mapping[str, Sequence[str]], key: str) -> str:
    values = attributes.get(key, ())
    return str(values[0]) if values else ""


def load_transcript_metadata(gtf_path: Path) -> dict[str, TranscriptMetadata]:
    """Load exact versioned transcript identity and CDS presence from one GTF."""
    path = Path(gtf_path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing GENCODE GTF: {path}")
    records: dict[str, dict[str, object]] = {}
    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Malformed GTF row at line {line_number}")
            if fields[2] not in {"transcript", "CDS"}:
                continue
            attributes = parse_gtf_attributes(fields[8])
            transcript_id = _first(attributes, "transcript_id")
            if not transcript_id or not VERSIONED_ENST_PATTERN.fullmatch(transcript_id):
                continue
            record = records.setdefault(
                transcript_id,
                {
                    "transcript_symbol": _first(attributes, "transcript_name"),
                    "gene_id": _first(attributes, "gene_id"),
                    "gene_symbol": _first(attributes, "gene_name"),
                    "transcript_type": _first(attributes, "transcript_type")
                    or _first(attributes, "transcript_biotype"),
                    "protein_id": _first(attributes, "protein_id"),
                    "strand": fields[6],
                    "seqid": fields[0],
                    "cds_length_nt": 0,
                },
            )
            if (
                str(record["gene_id"]) != _first(attributes, "gene_id")
                or str(record["strand"]) != fields[6]
                or str(record["seqid"]) != fields[0]
            ):
                raise ValueError(f"Conflicting GTF transcript identity for {transcript_id}")
            if fields[2] == "transcript":
                record["transcript_symbol"] = _first(attributes, "transcript_name")
                record["gene_id"] = _first(attributes, "gene_id")
                record["gene_symbol"] = _first(attributes, "gene_name")
                record["transcript_type"] = _first(attributes, "transcript_type") or _first(
                    attributes, "transcript_biotype"
                )
                record["strand"] = fields[6]
            else:
                try:
                    length = int(fields[4]) - int(fields[3]) + 1
                except ValueError as error:
                    raise ValueError(f"Invalid GTF coordinate at line {line_number}") from error
                if length <= 0:
                    raise ValueError(f"Non-positive GTF CDS length at line {line_number}")
                record["cds_length_nt"] = int(record["cds_length_nt"]) + length
                protein_id = _first(attributes, "protein_id")
                if protein_id:
                    current = str(record["protein_id"])
                    if current and current != protein_id:
                        raise ValueError(f"Conflicting protein_id for {transcript_id}")
                    record["protein_id"] = protein_id

    output: dict[str, TranscriptMetadata] = {}
    for transcript_id, record in records.items():
        transcript_symbol = str(record["transcript_symbol"])
        gene_id = str(record["gene_id"])
        gene_symbol = str(record["gene_symbol"])
        strand = str(record["strand"])
        if not transcript_symbol or not gene_id or not gene_symbol or strand not in {"+", "-"}:
            continue
        output[transcript_id] = TranscriptMetadata(
            transcript_id=transcript_id,
            transcript_id_base=transcript_id.split(".", 1)[0],
            transcript_symbol=transcript_symbol,
            gene_id=gene_id,
            gene_symbol=gene_symbol,
            transcript_type=str(record["transcript_type"]),
            protein_id=str(record["protein_id"]),
            strand=strand,
            seqid=str(record["seqid"]),
            cds_length_nt=int(record["cds_length_nt"]),
        )
    if not output:
        raise ValueError(f"No versioned GENCODE transcripts loaded from {path}")

    symbols: dict[str, str] = {}
    for transcript in output.values():
        previous = symbols.setdefault(transcript.transcript_symbol, transcript.transcript_id)
        if previous != transcript.transcript_id:
            raise ValueError(
                "GENCODE transcript_symbol is not unique within the registered "
                f"release: {transcript.transcript_symbol}"
            )
    return output
