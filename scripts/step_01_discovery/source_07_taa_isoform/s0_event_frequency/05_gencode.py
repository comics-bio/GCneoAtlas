# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Resolve the measured transcript against GENCODE v49 and derive its parent gene, biotype and CDS
# extent from the annotation.
# Construct a transcript-specific event key.
# Two differently expressed isoforms of one gene must remain separate events.

"""Minimal GENCODE v49 transcript metadata required by TAA S0."""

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
    tags: tuple[str, ...]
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
    """Load exact versioned transcript identities and CDS lengths from GENCODE v49."""
    path = Path(gtf_path)
    if path.is_symlink() or not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing regular GENCODE GTF: {path}")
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
            if not transcript_id or VERSIONED_ENST_PATTERN.fullmatch(transcript_id) is None:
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
                    "tags": set(attributes.get("tag", ())),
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
                record["tags"].update(attributes.get("tag", ()))  # type: ignore[union-attr]
                continue
            try:
                start = int(fields[3])
                end = int(fields[4])
                phase = int(fields[7])
            except ValueError as error:
                raise ValueError(
                    f"Invalid GTF CDS coordinate or phase at line {line_number}"
                ) from error
            if start < 1 or end < start or phase not in {0, 1, 2}:
                raise ValueError(f"Invalid GTF CDS coordinate or phase at line {line_number}")
            record["cds_length_nt"] = int(record["cds_length_nt"]) + end - start + 1
            protein_id = _first(attributes, "protein_id")
            if protein_id:
                current = str(record["protein_id"])
                if current and current != protein_id:
                    raise ValueError(f"Conflicting protein_id for {transcript_id}")
                record["protein_id"] = protein_id

    output: dict[str, TranscriptMetadata] = {}
    for transcript_id, record in records.items():
        symbol = str(record["transcript_symbol"])
        gene_id = str(record["gene_id"])
        gene_symbol = str(record["gene_symbol"])
        strand = str(record["strand"])
        if not symbol or not gene_id or not gene_symbol or strand not in {"+", "-"}:
            continue
        output[transcript_id] = TranscriptMetadata(
            transcript_id=transcript_id,
            transcript_id_base=transcript_id.split(".", 1)[0],
            transcript_symbol=symbol,
            gene_id=gene_id,
            gene_symbol=gene_symbol,
            transcript_type=str(record["transcript_type"]),
            protein_id=str(record["protein_id"]),
            strand=strand,
            seqid=str(record["seqid"]),
            tags=tuple(sorted(str(tag) for tag in record["tags"])),
            cds_length_nt=int(record["cds_length_nt"]),
        )
    if not output:
        raise ValueError(f"No versioned GENCODE transcripts loaded from {path}")
    symbols: dict[str, str] = {}
    for transcript in output.values():
        previous = symbols.setdefault(transcript.transcript_symbol, transcript.transcript_id)
        if previous != transcript.transcript_id:
            raise ValueError(
                "GENCODE transcript_symbol is not unique within the registered release: "
                f"{transcript.transcript_symbol}"
            )
    return output


def format_taa_event_id(transcript_symbol: object) -> str:
    """Use the GENCODE transcript display symbol, never ENST, as event_id."""
    symbol = str(transcript_symbol or "").strip()
    if not symbol or any(token in symbol for token in ("|", ";", "\t", "\n", " ")):
        raise ValueError(f"Invalid TAA transcript_symbol: {transcript_symbol}")
    if VERSIONED_ENST_PATTERN.fullmatch(symbol):
        raise ValueError("TAA event_id must not repeat the versioned transcript_id")
    return symbol
