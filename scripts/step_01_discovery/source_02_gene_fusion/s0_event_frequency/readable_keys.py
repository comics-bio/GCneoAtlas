# Biological logic | Gene fusions | S0 Event frequency
# Construct reproducible biological identifiers from normalized fields.
# For fusions, preserve the ordered partners, positions and strand information.
# Reversing the fusion direction or changing a breakpoint must not collapse into the
# same gene-pair label.

"""Deterministic, human-readable biological key builders."""

from __future__ import annotations

import re

ALLOWED_SOURCE_IDS = frozenset({"SNV", "INDEL", "Fusion", "Splicing", "Editing", "TAA"})
DNA_PATTERN = re.compile(r"^[ACGTN-]+$")
PROTEIN_CHANGE_PATTERN = re.compile(r"^p\.[A-Z*][0-9]+.+$")
ENST_PATTERN = re.compile(r"^ENST[0-9]+(?:\.[0-9]+)?$")
TRANSCRIPT_SYMBOL_PATTERN = re.compile(r"^[^\s|;]+$")


def required_text(value: object, label: str) -> str:
    """Return stripped text or fail before a pseudo-key can be built."""
    text = str(value or "").strip()
    if not text or text.upper() in {"NA", "N/A", "NONE", "NULL"}:
        raise ValueError(f"Missing required key field: {label}")
    return text


def normalize_source_id(value: object) -> str:
    """Validate the six-class source identifier."""
    source_id = required_text(value, "source_id")
    if source_id not in ALLOWED_SOURCE_IDS:
        raise ValueError(f"Unsupported source_id: {source_id}")
    return source_id


def normalize_gene_symbol(value: object, label: str = "gene_symbol") -> str:
    """Normalize a publication gene label while retaining explicit intergenic partners."""
    gene = required_text(value, label)
    if any(token in gene for token in ("|", ";", "\t", "\n")):
        raise ValueError(f"Invalid {label}: {value}")
    return "intergenic" if gene.lower() == "intergenic" else gene.upper()


def normalize_strand(
    value: object,
    label: str = "strand",
    *,
    allow_unresolved: bool = False,
) -> str:
    """Normalize strand while making unresolved admission an explicit choice."""
    strand = required_text(value, label)
    aliases = {"+": "+", "plus": "+", "1": "+", "-": "-", "minus": "-", "-1": "-"}
    if allow_unresolved and strand.lower() == "unresolved":
        return "unresolved"
    normalized = aliases.get(strand.lower())
    if normalized is None:
        raise ValueError(f"Invalid {label}: {value}")
    return normalized


def positive_integer(value: object, label: str) -> int:
    """Normalize a positive 1-based coordinate."""
    try:
        number = int(str(value))
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid {label}: {value}") from error
    if number < 1:
        raise ValueError(f"Invalid {label}: {value}")
    return number


def normalize_chromosome(value: object) -> str:
    """Normalize autosome/sex/mitochondrial chromosome spelling."""
    chromosome = required_text(value, "chromosome")
    chromosome = re.sub(r"^chr", "", chromosome, flags=re.IGNORECASE).upper()
    chromosome = "MT" if chromosome in {"M", "MT"} else chromosome
    if chromosome not in {str(index) for index in range(1, 23)} | {"X", "Y", "MT"}:
        raise ValueError(f"Unsupported chromosome: {value}")
    return f"chr{chromosome}"


def normalize_allele(value: object, label: str) -> str:
    """Normalize one REF/ALT allele while retaining explicit deletions."""
    allele = required_text(value, label).upper()
    if not DNA_PATTERN.fullmatch(allele):
        raise ValueError(f"Invalid {label}: {value}")
    return allele


def normalize_minimal_variant(
    position_1based: object, ref: object, alt: object
) -> tuple[int, str, str]:
    """Trim shared allele context; left alignment remains reference-validated upstream."""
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
    """Return SNV or INDEL; MNV/complex substitutions remain explicit failures."""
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
    """Build the approved readable exact-variant identifier."""
    build = required_text(genome_build, "genome_build")
    if build not in {"GRCh37", "GRCh38"}:
        raise ValueError(f"Unsupported genome_build: {build}")
    chrom = normalize_chromosome(chromosome)
    position, ref_text, alt_text = normalize_minimal_variant(position_1based, ref, alt)
    return f"{build} {chrom}:{position} {ref_text}>{alt_text}"


def normalize_protein_change(value: object) -> str:
    """Validate one short protein HGVS-like display string."""
    protein_change = required_text(value, "protein_change")
    protein_change = protein_change.split(":", 1)[-1]
    if not PROTEIN_CHANGE_PATTERN.fullmatch(protein_change):
        raise ValueError(f"Nonstandard protein_change: {value}")
    return protein_change


def format_snv_indel_event_id(gene_symbol: object, protein_change: object) -> str:
    """Build a publication-readable SNV/INDEL event ID."""
    gene = required_text(gene_symbol, "gene_symbol").upper()
    protein = normalize_protein_change(protein_change)
    return f"{gene} {protein}"


def format_fusion_event_id(
    gene_symbol_5prime: object,
    gene_symbol_3prime: object,
    chromosome_5prime: object,
    breakpoint_5prime_1based: object,
    strand_5prime: object,
    chromosome_3prime: object,
    breakpoint_3prime_1based: object,
    strand_3prime: object,
) -> str:
    """Build the approved directional fusion event ID from paired structured fields."""
    gene_5prime = normalize_gene_symbol(gene_symbol_5prime, "gene_symbol_5prime")
    gene_3prime = normalize_gene_symbol(gene_symbol_3prime, "gene_symbol_3prime")
    chrom_5prime = normalize_chromosome(chromosome_5prime)
    chrom_3prime = normalize_chromosome(chromosome_3prime)
    position_5prime = positive_integer(breakpoint_5prime_1based, "breakpoint_5prime_1based")
    position_3prime = positive_integer(breakpoint_3prime_1based, "breakpoint_3prime_1based")
    orientation_5prime = normalize_strand(strand_5prime, "strand_5prime", allow_unresolved=True)
    orientation_3prime = normalize_strand(strand_3prime, "strand_3prime", allow_unresolved=True)
    return (
        f"{gene_5prime}-{gene_3prime} "
        f"{chrom_5prime}:{position_5prime}({orientation_5prime})-"
        f"{chrom_3prime}:{position_3prime}({orientation_3prime})"
    )


def format_splicing_event_id(
    gene_symbol: object,
    chromosome: object,
    junction_start_1based: object,
    junction_end_1based: object,
    strand: object,
) -> str:
    """Build the approved gene-aware, strand-aware splice-junction event ID."""
    gene = normalize_gene_symbol(gene_symbol)
    chrom = normalize_chromosome(chromosome)
    start = positive_integer(junction_start_1based, "junction_start_1based")
    end = positive_integer(junction_end_1based, "junction_end_1based")
    if start > end:
        raise ValueError(f"Splicing junction start exceeds end: {start}>{end}")
    orientation = normalize_strand(strand)
    return f"{gene} {chrom}:{start}-{end} ({orientation})"


def format_editing_event_id(
    gene_symbol: object,
    protein_change: object,
    chromosome: object,
    position_1based: object,
    ref: object,
    alt: object,
    editing_class: object,
    strand: object,
) -> str:
    """Build the approved coding RNA-editing event ID from structured fields."""
    gene = normalize_gene_symbol(gene_symbol)
    protein = normalize_protein_change(protein_change)
    chrom = normalize_chromosome(chromosome)
    position = positive_integer(position_1based, "position_1based")
    ref_text = normalize_allele(ref, "ref")
    alt_text = normalize_allele(alt, "alt")
    if ref_text == alt_text:
        raise ValueError("Editing REF and ALT must differ")
    edit_class = required_text(editing_class, "editing_class")
    if not re.fullmatch(r"(?:[ACGT]-to-[ACGTI]|other)", edit_class, flags=re.IGNORECASE):
        raise ValueError(f"Invalid editing_class: {editing_class}")
    orientation = normalize_strand(strand)
    return (
        f"{gene} {protein} {chrom}:{position} {ref_text}>{alt_text} ({edit_class}, {orientation})"
    )


def format_taa_event_id(transcript_symbol: object) -> str:
    """Use the human-readable GENCODE transcript name as the TAA event ID."""
    symbol = required_text(transcript_symbol, "transcript_symbol")
    if not TRANSCRIPT_SYMBOL_PATTERN.fullmatch(symbol):
        raise ValueError(f"Invalid transcript_symbol: {transcript_symbol}")
    return symbol


def is_stop_gained(protein_change: object, consequence: object = "") -> bool:
    """Identify nonsense/stop-gained events that do not encode a substituted residue."""
    protein = str(protein_change or "").strip()
    consequence_text = str(consequence or "").strip().lower()
    return (
        "stop_gained" in consequence_text
        or "nonsense" in consequence_text
        or bool(re.fullmatch(r"p\.[A-Z][0-9]+\*", protein))
    )


def transcript_id_base(value: object) -> str:
    """Return a versionless ENST identifier after validation."""
    transcript = required_text(value, "transcript_id")
    if not ENST_PATTERN.fullmatch(transcript):
        raise ValueError(f"Invalid ENST transcript_id: {value}")
    return transcript.split(".", 1)[0]


def normalize_hla_allele(value: object) -> str:
    """Normalize HLA-I spelling to HLA-X*NN:NN."""
    allele = required_text(value, "hla_allele").upper().replace("_", "-")
    allele = allele.replace("HLA-", "")
    match = re.fullmatch(r"([ABC])\*?([0-9]{2}):?([0-9]{2})", allele)
    if not match:
        raise ValueError(f"Invalid HLA allele: {value}")
    return f"HLA-{match.group(1)}*{match.group(2)}:{match.group(3)}"
