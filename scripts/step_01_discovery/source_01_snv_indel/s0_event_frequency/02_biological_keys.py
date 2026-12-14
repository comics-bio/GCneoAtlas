# Biological logic | SNVs and indels | S0 Event frequency
# Normalize the genomic allele and protein change on the declared genome build.
# Prefer the source ENST when it resolves.
# For a fallback, require an unambiguous gene and a coding transcript with a valid ORF, then
# prefer MANE Select before length and identifier tie breaks.

"""Normalize SNV/INDEL keys and select build-matched GENCODE transcripts."""

from __future__ import annotations

import re
from pathlib import Path
from typing import NamedTuple

DNA_PATTERN = re.compile(r"^[ACGTN-]+$")
PROTEIN_CHANGE_PATTERN = re.compile(r"^p\.[A-Z*][0-9]+.+$")
ENST_PATTERN = re.compile(r"^ENST[0-9]+(?:\.[0-9]+)?$")


def required_text(value: object, label: str) -> str:
    text = str(value or "").strip()
    if not text or text.upper() in {"NA", "N/A", "NONE", "NULL"}:
        raise ValueError(f"Missing required key field: {label}")
    return text


def normalize_chromosome(value: object) -> str:
    chromosome = required_text(value, "chromosome")
    chromosome = re.sub(r"^chr", "", chromosome, flags=re.IGNORECASE).upper()
    chromosome = "MT" if chromosome in {"M", "MT"} else chromosome
    allowed = {str(index) for index in range(1, 23)} | {"X", "Y", "MT"}
    if chromosome not in allowed:
        raise ValueError(f"Unsupported chromosome: {value}")
    return f"chr{chromosome}"


def normalize_allele(value: object, label: str) -> str:
    allele = required_text(value, label).upper()
    if not DNA_PATTERN.fullmatch(allele):
        raise ValueError(f"Invalid {label}: {value}")
    return allele


def normalize_minimal_variant(
    position_1based: object, ref: object, alt: object
) -> tuple[int, str, str]:
    """Trim shared context; reference-based left alignment remains upstream."""
    try:
        position = int(str(position_1based))
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid position_1based: {position_1based}") from error
    if position < 1:
        raise ValueError(f"Invalid position_1based: {position}")
    ref_text = normalize_allele(ref, "ref")
    alt_text = normalize_allele(alt, "alt")
    if ref_text == alt_text:
        raise ValueError("REF and ALT must differ")
    while len(ref_text) > 1 and len(alt_text) > 1 and ref_text[-1] == alt_text[-1]:
        ref_text = ref_text[:-1]
        alt_text = alt_text[:-1]
    while len(ref_text) > 1 and len(alt_text) > 1 and ref_text[0] == alt_text[0]:
        ref_text = ref_text[1:]
        alt_text = alt_text[1:]
        position += 1
    return position, ref_text, alt_text


def classify_variant_type(ref: str, alt: str) -> str:
    if len(ref) == 1 and len(alt) == 1 and ref != "-" and alt != "-":
        return "SNV"
    if ref == "-" or alt == "-" or len(ref) != len(alt):
        return "INDEL"
    raise ValueError(f"Variant is neither SNV nor INDEL: {ref}>{alt}")


def format_variant_id(
    genome_build: object,
    chromosome: object,
    position_1based: object,
    ref: object,
    alt: object,
) -> str:
    build = required_text(genome_build, "genome_build")
    if build not in {"GRCh37", "GRCh38"}:
        raise ValueError(f"Unsupported genome_build: {build}")
    chrom = normalize_chromosome(chromosome)
    position, ref_text, alt_text = normalize_minimal_variant(position_1based, ref, alt)
    return f"{build} {chrom}:{position} {ref_text}>{alt_text}"


def normalize_protein_change(value: object) -> str:
    protein_change = required_text(value, "protein_change").split(":", 1)[-1]
    if not PROTEIN_CHANGE_PATTERN.fullmatch(protein_change):
        raise ValueError(f"Nonstandard protein_change: {value}")
    return protein_change


def format_snv_indel_event_id(gene_symbol: object, protein_change: object) -> str:
    gene = required_text(gene_symbol, "gene_symbol").upper()
    return f"{gene} {normalize_protein_change(protein_change)}"


def is_stop_gained(protein_change: object, consequence: object = "") -> bool:
    protein = str(protein_change or "").strip()
    consequence_text = str(consequence or "").strip().lower()
    return (
        "stop_gained" in consequence_text
        or "nonsense" in consequence_text
        or bool(re.fullmatch(r"p\.[A-Z][0-9]+\*", protein))
    )


def transcript_id_base(value: object) -> str:
    transcript = required_text(value, "transcript_id")
    if not ENST_PATTERN.fullmatch(transcript):
        raise ValueError(f"Invalid ENST transcript_id: {value}")
    return transcript.split(".", 1)[0]


class TranscriptRecord(NamedTuple):
    transcript_id: str
    transcript_id_base: str
    transcript_symbol: str
    gene_id: str
    gene_symbol: str
    transcript_type: str
    tags: tuple[str, ...]
    cds_length: int
    transcript_length: int

    @property
    def is_protein_coding(self) -> bool:
        return self.transcript_type == "protein_coding"

    @property
    def has_valid_orf(self) -> bool:
        return self.cds_length > 0 and self.cds_length % 3 == 0

    @property
    def is_mane_select(self) -> bool:
        return any(tag in {"MANE_Select", "MANE Select"} for tag in self.tags)


def parse_gtf_attributes(text: str) -> dict[str, list[str]]:
    attributes: dict[str, list[str]] = {}
    for match in re.finditer(r'([^;\s]+)\s+"([^"]*)"\s*;', text):
        attributes.setdefault(match.group(1), []).append(match.group(2))
    return attributes


def _first(attributes: dict[str, list[str]], key: str) -> str:
    values = attributes.get(key, [])
    return values[0] if values else ""


def load_transcript_registry(gtf_path: Path) -> dict[str, TranscriptRecord]:
    """Stream one GTF and retain transcript-selection metadata."""
    gtf_path = Path(gtf_path)
    if not gtf_path.is_file() or gtf_path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty GENCODE GTF: {gtf_path}")
    metadata: dict[str, dict[str, object]] = {}
    with gtf_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] not in {"transcript", "exon", "CDS"}:
                continue
            attributes = parse_gtf_attributes(fields[8])
            transcript = _first(attributes, "transcript_id")
            if not transcript:
                continue
            base = transcript.split(".", 1)[0]
            row = metadata.setdefault(
                base,
                {
                    "transcript_id": transcript,
                    "transcript_symbol": _first(attributes, "transcript_name"),
                    "gene_id": _first(attributes, "gene_id"),
                    "gene_symbol": _first(attributes, "gene_name").upper(),
                    "transcript_type": _first(attributes, "transcript_type")
                    or _first(attributes, "transcript_biotype"),
                    "tags": set(attributes.get("tag", [])),
                    "cds_length": 0,
                    "transcript_length": 0,
                },
            )
            if fields[2] == "transcript":
                row["transcript_id"] = transcript
                row["transcript_symbol"] = _first(attributes, "transcript_name")
                row["gene_id"] = _first(attributes, "gene_id")
                row["gene_symbol"] = _first(attributes, "gene_name").upper()
                row["transcript_type"] = _first(attributes, "transcript_type") or _first(
                    attributes, "transcript_biotype"
                )
                row["tags"].update(attributes.get("tag", []))
            length = int(fields[4]) - int(fields[3]) + 1
            if fields[2] == "CDS":
                row["cds_length"] = int(row["cds_length"]) + length
            elif fields[2] == "exon":
                row["transcript_length"] = int(row["transcript_length"]) + length

    registry: dict[str, TranscriptRecord] = {}
    for base, row in metadata.items():
        transcript = str(row["transcript_id"])
        if transcript.startswith("ENST"):
            registry[base] = TranscriptRecord(
                transcript_id=transcript,
                transcript_id_base=base,
                transcript_symbol=str(row["transcript_symbol"]),
                gene_id=str(row["gene_id"]),
                gene_symbol=str(row["gene_symbol"]),
                transcript_type=str(row["transcript_type"]),
                tags=tuple(sorted(str(tag) for tag in row["tags"])),
                cds_length=int(row["cds_length"]),
                transcript_length=int(row["transcript_length"]),
            )
    if not registry:
        raise ValueError(f"No ENST transcript records loaded from {gtf_path}")
    return registry


def gene_index(registry: dict[str, object]) -> dict[str, list[object]]:
    indexed: dict[str, list[object]] = {}
    for transcript in registry.values():
        aliases = {
            transcript.gene_symbol.strip().upper(),
            transcript.gene_id.split(".", 1)[0].strip().upper(),
        }
        for alias in sorted(aliases - {""}):
            indexed.setdefault(alias, []).append(transcript)
    return indexed


def resolve_gene_identity(
    source_gene_symbol: object,
    source_transcript_id: object,
    registry: dict[str, object],
    indexed_by_gene: dict[str, list[object]],
) -> tuple[str, str, str, str]:
    """Resolve a GENCODE gene identity without gating recurrence."""
    source_gene = str(source_gene_symbol or "").strip().upper()
    source_transcript = str(source_transcript_id or "").strip()
    if source_transcript:
        try:
            base = transcript_id_base(source_transcript)
        except ValueError:
            base = ""
        if base and base in registry:
            transcript = registry[base]
            status = (
                "source_gene_matches_gencode_gene_name"
                if source_gene == transcript.gene_symbol
                else "source_gene_replaced_by_transcript_gencode_identity"
            )
            return (
                transcript.gene_id,
                transcript.gene_symbol,
                "selected_transcript_gencode",
                status,
            )
    identities = sorted(
        {
            (transcript.gene_id, transcript.gene_symbol)
            for transcript in indexed_by_gene.get(source_gene, [])
            if transcript.gene_id and transcript.gene_symbol
        }
    )
    if len(identities) == 1:
        gene_id, gene_symbol = identities[0]
        status = (
            "source_gene_matches_gencode_gene_name"
            if source_gene == gene_symbol
            else "source_gene_id_replaced_by_gencode_gene_name"
        )
        return gene_id, gene_symbol, "gencode_gene_alias", status
    if len(identities) > 1:
        return "", source_gene, "source_record", "ambiguous_gencode_gene_alias"
    return "", source_gene, "source_record", "unresolved_in_gencode_annotation"


def select_transcript(
    source_transcript_id: object,
    gene_symbol: object,
    registry: dict[str, object],
    indexed_by_gene: dict[str, list[object]],
) -> tuple[object, str]:
    """Use source transcript, then MANE Select, then a deterministic fallback."""
    source_text = str(source_transcript_id or "").strip()
    if source_text:
        try:
            base = transcript_id_base(source_text)
        except ValueError:
            base = ""
        if base and base in registry:
            return registry[base], "maf_transcript"

    gene = str(gene_symbol or "").strip().upper()
    candidates = [
        transcript
        for transcript in indexed_by_gene.get(gene, [])
        if transcript.is_protein_coding and transcript.has_valid_orf
    ]
    if not candidates:
        raise ValueError(f"No protein-coding valid-ORF transcript for gene {gene}")
    gene_ids = {transcript.gene_id for transcript in candidates}
    if len(gene_ids) > 1:
        raise ValueError(f"Ambiguous GENCODE gene alias {gene}: {sorted(gene_ids)}")
    mane = [transcript for transcript in candidates if transcript.is_mane_select]
    pool = mane or candidates
    selected = sorted(
        pool,
        key=lambda transcript: (
            -transcript.cds_length,
            -transcript.transcript_length,
            transcript.transcript_id,
        ),
    )[0]
    return selected, "mane_select" if mane else "deterministic_gene_fallback"
