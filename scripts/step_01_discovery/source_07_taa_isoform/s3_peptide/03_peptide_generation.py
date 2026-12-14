# Biological logic | Tumor-associated isoforms | S3 Peptide generation
# Translate each admitted complete CDS and compare it with the native protein.
# Slide 8–11 aa HLA-I windows across source proteins only and preserve the corresponding coding
# nucleotide coordinates.
# Same-gene comparator proteins do not generate additional candidates in this step.

"""Admit exact TAA isoform contexts and generate HLA-I peptide occurrences."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Mapping, Sequence

from Bio.Seq import Seq

AMINO_ACID_PATTERN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
DNA_PATTERN = re.compile(r"^[ACGT]+$")
HLA_I_LENGTHS = (8, 9, 10, 11)
MS_PEPTIDE_LENGTHS = tuple(range(5, 46))
CONTEXT_TYPE = "taa_transcript_isoform"
PROJECTION_MODEL = "exact_versioned_gencode_transcript"
REFERENCE_ANNOTATION_VERSION = "GENCODE_v49"
EVIDENCE_BOUNDARY = "non_mutant_taa_isoform_candidate_peptide"


@dataclass(frozen=True)
class PeptideContext:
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

    @property
    def relation_key(self) -> tuple[str, str]:
        return self.event_id, self.transcript_id


def _integer(row: Mapping[str, object], field: str, row_number: int) -> int:
    value = str(row.get(field, "")).strip()
    try:
        return int(value)
    except ValueError as exc:
        raise ValueError(
            f"TAA S2 context has non-integer {field} at row {row_number}: {value}"
        ) from exc


def translate_cds(
    cds_nt: object,
    *,
    force_start_methionine: bool = False,
    mitochondrial: bool = False,
) -> str:
    """Translate exact coding DNA with the applicable vertebrate code."""
    sequence = str(cds_nt or "").upper()
    if not DNA_PATTERN.fullmatch(sequence):
        raise ValueError("CDS contains blank or non-ACGT sequence")
    if len(sequence) % 3:
        raise ValueError("CDS length is not divisible by three")
    translated = str(Seq(sequence).translate(table=2 if mitochondrial else 1))
    if force_start_methionine and translated:
        translated = "M" + translated[1:]
    return translated


def _validate_translation(context: PeptideContext, row_number: int) -> None:
    mitochondrial = context.seqid in {"chrM", "MT", "M"}
    raw_translation = translate_cds(context.cds_nt, mitochondrial=mitochondrial)
    if "*" in raw_translation.rstrip("*") or raw_translation.endswith("**"):
        raise ValueError(
            f"TAA S2 context contains an internal or repeated stop at row {row_number}"
        )
    raw_protein = raw_translation.rstrip("*")
    forced_translation = translate_cds(
        context.cds_nt,
        force_start_methionine="non_ATG_start" in context.tags,
        mitochondrial=mitochondrial,
    ).rstrip("*")
    if raw_protein == context.protein_sequence:
        expected_status = "exact_gencode_cds_protein_round_trip"
    elif "non_ATG_start" in context.tags and forced_translation == context.protein_sequence:
        expected_status = "gencode_non_atg_first_residue_exception"
    else:
        raise ValueError(
            f"TAA S2 CDS/protein identity fails at row {row_number}: {context.transcript_id}"
        )
    if context.translation_status != expected_status:
        raise ValueError(
            f"TAA S2 reconstruction status differs from sequence evidence at row "
            f"{row_number}: observed={context.translation_status};"
            f"expected={expected_status}"
        )


def admit_contexts(rows: Sequence[Mapping[str, object]]) -> list[PeptideContext]:
    """Validate S2 context identity and sequence evidence used by S3."""
    contexts: list[PeptideContext] = []
    context_keys: set[tuple[str, ...]] = set()
    event_gene: dict[str, tuple[str, str]] = {}
    source_by_event: dict[str, tuple[str, str]] = {}
    allowed_roles = {"source_transcript", "same_gene_isoform_comparator"}
    for row_number, row in enumerate(rows, start=2):
        values = {
            field: str(row.get(field, "")).strip()
            for field in (
                "source_id",
                "event_id",
                "transcript_id",
                "transcript_symbol",
                "gene_id",
                "gene_symbol",
                "protein_id",
                "chromosome",
                "strand",
                "context_type",
                "projection_model",
                "isoform_cds_nt",
                "isoform_protein_sequence",
                "gtf_tags",
                "partial_cds_flags",
                "cds_completeness_status",
                "transcript_round_trip_status",
                "cds_round_trip_status",
                "transcript_selection",
                "sequence_reconstruction_status",
                "reference_annotation_version",
            )
        }
        required = (
            "source_id",
            "event_id",
            "transcript_id",
            "transcript_symbol",
            "gene_id",
            "gene_symbol",
            "protein_id",
            "chromosome",
            "strand",
            "context_type",
            "projection_model",
            "isoform_cds_nt",
            "isoform_protein_sequence",
            "cds_completeness_status",
            "transcript_round_trip_status",
            "cds_round_trip_status",
            "transcript_selection",
            "sequence_reconstruction_status",
            "reference_annotation_version",
        )
        blanks = [field for field in required if not values[field]]
        if blanks:
            raise ValueError(
                f"TAA S2 context has blank required fields at row {row_number}: {blanks}"
            )
        if (
            values["source_id"] != "TAA"
            or values["context_type"] != CONTEXT_TYPE
            or values["projection_model"] != PROJECTION_MODEL
            or values["reference_annotation_version"] != REFERENCE_ANNOTATION_VERSION
        ):
            raise ValueError(
                f"TAA S2 context identity is outside the S3 contract at row {row_number}"
            )
        if values["transcript_selection"] not in allowed_roles:
            raise ValueError(
                f"Unknown TAA transcript selection at row {row_number}: "
                f"{values['transcript_selection']}"
            )
        if values["strand"] not in {"+", "-"}:
            raise ValueError(f"Invalid TAA strand at row {row_number}")
        if (
            values["partial_cds_flags"]
            or values["cds_completeness_status"] != "complete"
            or values["transcript_round_trip_status"] != "exact_cds_within_same_version_transcript"
            or values["cds_round_trip_status"]
            != "exact_genome_assembled_cds_matches_registered_cds"
        ):
            raise ValueError(
                f"Partial or non-round-trip TAA context reached S3 at row {row_number}"
            )

        reading_frame = _integer(row, "reading_frame", row_number)
        orf_start = _integer(row, "orf_start_aa_1based", row_number)
        orf_end = _integer(row, "orf_end_aa_1based", row_number)
        cds_length = _integer(row, "cds_length_nt", row_number)
        cds_nt = values["isoform_cds_nt"].upper()
        protein = values["isoform_protein_sequence"].upper()
        if reading_frame != 0 or orf_start != 1 or orf_end != len(protein):
            raise ValueError(
                f"TAA native isoform ORF coordinates are inconsistent at row {row_number}"
            )
        if not DNA_PATTERN.fullmatch(cds_nt) or len(cds_nt) % 3:
            raise ValueError(f"Illegal TAA CDS at row {row_number}")
        if cds_length != len(cds_nt):
            raise ValueError(f"TAA cds_length_nt mismatch at row {row_number}")
        if not AMINO_ACID_PATTERN.fullmatch(protein):
            raise ValueError(f"Illegal TAA protein sequence at row {row_number}")
        if len(cds_nt) not in {3 * len(protein), 3 * (len(protein) + 1)}:
            raise ValueError(f"TAA CDS/protein lengths are inconsistent at row {row_number}")

        context = PeptideContext(
            event_id=values["event_id"],
            transcript_id=values["transcript_id"],
            transcript_symbol=values["transcript_symbol"],
            gene_id=values["gene_id"],
            gene_symbol=values["gene_symbol"],
            protein_id=values["protein_id"],
            transcript_role=values["transcript_selection"],
            cds_nt=cds_nt,
            protein_sequence=protein,
            translation_status=values["sequence_reconstruction_status"],
            strand=values["strand"],
            seqid=values["chromosome"],
            tags=tuple(filter(None, values["gtf_tags"].split(";"))),
        )
        _validate_translation(context, row_number)
        context_key = (
            "TAA",
            context.event_id,
            context.transcript_id,
            CONTEXT_TYPE,
            PROJECTION_MODEL,
            str(reading_frame),
            str(orf_start),
            str(orf_end),
        )
        if context_key in context_keys:
            raise ValueError(f"Duplicate TAA context key at row {row_number}")
        context_keys.add(context_key)
        gene_key = (context.gene_id, context.gene_symbol)
        previous_gene = event_gene.setdefault(context.event_id, gene_key)
        if previous_gene != gene_key:
            raise ValueError(f"Cross-gene context relation within event {context.event_id}")
        if context.transcript_role == "source_transcript":
            if context.event_id != context.transcript_symbol:
                raise ValueError(f"TAA source event/transcript symbol mismatch at row {row_number}")
            source_key = (context.transcript_id, context.gene_id)
            previous_source = source_by_event.setdefault(context.event_id, source_key)
            if previous_source != source_key:
                raise ValueError(f"Multiple source transcripts for TAA event {context.event_id}")
        contexts.append(context)

    source_count_by_event = {
        event_id: sum(
            context.event_id == event_id and context.transcript_role == "source_transcript"
            for context in contexts
        )
        for event_id in event_gene
    }
    invalid_source_counts = {
        event_id: count for event_id, count in source_count_by_event.items() if count > 1
    }
    if invalid_source_counts:
        raise ValueError(
            f"TAA S2 event source-context cardinality failure: {invalid_source_counts}"
        )
    if not source_by_event:
        raise ValueError("TAA S2 contains no peptide-generating source context")
    return contexts


def generate_peptide_occurrences(
    contexts: Sequence[PeptideContext],
    lengths: Sequence[int] = HLA_I_LENGTHS,
    *,
    peptide_purpose: str = "HLA-I",
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Generate source-isoform windows; HLA-I remains the default contract."""
    allowed = tuple(sorted(set(int(length) for length in lengths)))
    if peptide_purpose not in {"HLA-I", "MS"}:
        raise ValueError(f"Unknown TAA peptide purpose: {peptide_purpose}")
    length_contract = HLA_I_LENGTHS if peptide_purpose == "HLA-I" else MS_PEPTIDE_LENGTHS
    if not allowed or any(length not in length_contract for length in allowed):
        raise ValueError(f"Unsupported TAA {peptide_purpose} peptide lengths: {allowed}")
    occurrences: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    for context in contexts:
        if context.transcript_role != "source_transcript":
            continue
        produced = 0
        for length in allowed:
            for start0 in range(len(context.protein_sequence) - length + 1):
                peptide = context.protein_sequence[start0 : start0 + length]
                start_nt0 = start0 * 3
                end_nt0 = (start0 + length) * 3
                coding_nt = context.cds_nt[start_nt0:end_nt0]
                translated = translate_cds(
                    coding_nt,
                    force_start_methionine=(start0 == 0 and "non_ATG_start" in context.tags),
                    mitochondrial=context.seqid in {"chrM", "MT", "M"},
                )
                if translated != peptide:
                    raise ValueError(
                        "Peptide coding-NT round-trip failure: "
                        f"{context.transcript_id}:{start0 + 1}"
                    )
                occurrences.append(
                    {
                        "source_id": "TAA",
                        "event_id": context.event_id,
                        "transcript_id": context.transcript_id,
                        "context_type": CONTEXT_TYPE,
                        "projection_model": PROJECTION_MODEL,
                        "reading_frame": 0,
                        "orf_start_aa_1based": 1,
                        "orf_end_aa_1based": len(context.protein_sequence),
                        "peptide_sequence": peptide,
                        "peptide_length": length,
                        "peptide_start_aa_1based": start0 + 1,
                        "peptide_end_aa_1based": start0 + length,
                        "peptide_coding_nt": coding_nt,
                        "gene_id": context.gene_id,
                        "gene_symbol": context.gene_symbol,
                        "transcript_symbol": context.transcript_symbol,
                        "evidence_boundary": EVIDENCE_BOUNDARY,
                    }
                )
                produced += 1
        if produced == 0:
            exclusions.append(
                {
                    "source_id": "TAA",
                    "event_id": context.event_id,
                    "transcript_id": context.transcript_id,
                    "mhc_class": peptide_purpose,
                    "failed_step": "S3_peptide",
                    "qc_reason": (
                        "no_legal_8_11mer_from_validated_isoform"
                        if peptide_purpose == "HLA-I"
                        else "no_legal_MS_peptide_from_validated_isoform"
                    ),
                }
            )

    occurrence_keys = [
        (
            row["source_id"],
            row["event_id"],
            row["transcript_id"],
            row["context_type"],
            row["projection_model"],
            row["reading_frame"],
            row["orf_start_aa_1based"],
            row["orf_end_aa_1based"],
            row["peptide_sequence"],
            row["peptide_start_aa_1based"],
            row["peptide_end_aa_1based"],
        )
        for row in occurrences
    ]
    if len(occurrence_keys) != len(set(occurrence_keys)):
        raise ValueError("Duplicate TAA peptide occurrence key")
    return occurrences, exclusions
