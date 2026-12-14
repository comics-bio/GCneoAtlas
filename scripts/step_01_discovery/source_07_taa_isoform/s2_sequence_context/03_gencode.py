# Biological logic | Tumor-associated isoforms | S2 Sequence reconstruction
# Recover ordered CDS segments, coding phase, strand and completeness evidence for
# each versioned ENST.
# Keep partial CDS flags available to reconstruction.
# A transcript with an annotated coding feature may still lack a complete translatable model.

"""Parse exact GENCODE v49 transcript identity and ordered CDS features."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

VERSIONED_ENST_PATTERN = re.compile(r"^ENST[0-9]+\.[0-9]+$")
PARTIAL_CDS_TAGS = frozenset({"cds_start_NF", "cds_end_NF"})


@dataclass(frozen=True)
class CdsFeature:
    seqid: str
    start_1based: int
    end_1based: int
    strand: str
    phase: int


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
    cds_features: tuple[CdsFeature, ...]

    @property
    def partial_cds_flags(self) -> tuple[str, ...]:
        return tuple(sorted(set(self.tags) & PARTIAL_CDS_TAGS))


def parse_gtf_attributes(text: str) -> dict[str, list[str]]:
    attributes: dict[str, list[str]] = {}
    for key, value in re.findall(r'([^;\s]+)\s+"([^"]*)"\s*;', text):
        attributes.setdefault(key, []).append(value)
    return attributes


def _first(attributes: Mapping[str, Sequence[str]], key: str) -> str:
    values = attributes.get(key, ())
    return str(values[0]) if values else ""


def load_transcript_metadata(gtf_path: Path) -> dict[str, TranscriptMetadata]:
    """Load exact versioned transcript models from one GENCODE release."""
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
                    "tags": set(attributes.get("tag", ())),
                    "cds_length_nt": 0,
                    "cds_features": [],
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
                start_1based = int(fields[3])
                end_1based = int(fields[4])
                phase = int(fields[7])
            except ValueError as error:
                raise ValueError(f"Invalid GTF CDS field at line {line_number}") from error
            length = end_1based - start_1based + 1
            if start_1based < 1 or length <= 0:
                raise ValueError(f"Invalid GTF CDS coordinate at line {line_number}")
            if phase not in {0, 1, 2}:
                raise ValueError(f"Invalid GTF CDS phase at line {line_number}")
            record["cds_length_nt"] = int(record["cds_length_nt"]) + length
            record["cds_features"].append(  # type: ignore[union-attr]
                CdsFeature(
                    seqid=fields[0],
                    start_1based=start_1based,
                    end_1based=end_1based,
                    strand=fields[6],
                    phase=phase,
                )
            )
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
            tags=tuple(sorted(str(tag) for tag in record["tags"])),
            cds_length_nt=int(record["cds_length_nt"]),
            cds_features=tuple(record["cds_features"]),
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
