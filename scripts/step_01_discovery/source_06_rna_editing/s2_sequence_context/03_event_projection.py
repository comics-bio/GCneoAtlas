# Biological logic | RNA editing | S2 Sequence reconstruction
# Independently project the genomic RNA allele into the selected coding strand.
# Verify the substrate, derive the edited codon and translate both sequences.
# Require the expected single missense outcome and retain explicit reasons for strand, reference
# or consequence failures.

"""Independently project one Editing S1 event onto its GENCODE CDS model."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path
from typing import Mapping

STAGE_ROOT = Path(__file__).resolve().parent
if str(STAGE_ROOT.parents[1]) not in sys.path:
    sys.path.insert(0, str(STAGE_ROOT.parents[1]))
MODELS = importlib.import_module("source_06_rna_editing.s2_sequence_context.02_transcript_models")
if Path(MODELS.__file__).resolve() != (STAGE_ROOT / "02_transcript_models.py").resolve():
    raise ImportError("Loaded unexpected Editing S2 transcript-model module")

TranscriptModel = MODELS.TranscriptModel
canonical_grch38_contig = MODELS.canonical_grch38_contig
reverse_complement = MODELS.reverse_complement
translate_nt = MODELS.translate_nt
ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def editing_class(ref: str, alt: str, strand: str) -> str:
    """Classify canonical genomic alleles in transcript direction."""
    return {
        ("A", "G", "+"): "A-to-I",
        ("T", "C", "-"): "A-to-I",
        ("C", "T", "+"): "C-to-U",
        ("G", "A", "-"): "C-to-U",
    }.get((str(ref).upper(), str(alt).upper(), str(strand).strip()), "other")


def format_event_id(fields: Mapping[str, object]) -> str:
    """Identify the gene-scoped genomic site, independently of protein consequences."""
    gene = str(fields["gene_symbol"]).strip()
    build = str(fields["genome_build"]).strip()
    chromosome = canonical_grch38_contig(fields["chromosome"])
    position = int(str(fields["position_1based"]))
    ref, alt = str(fields["ref"]).upper(), str(fields["alt"]).upper()
    strand = str(fields["strand"]).strip()
    if not gene or not build or strand not in {"+", "-"} or position < 1:
        raise ValueError("Editing site requires gene, build, positive position and strand")
    if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
        raise ValueError("Editing site requires one genomic nucleotide substitution")
    return f"{gene}|{build}|{chromosome}|{position}|{ref}>{alt}|{strand}"


def cds_index_for_genomic_position(model: TranscriptModel, position_1based: int) -> int | None:
    offset = 0
    for start, end in model.cds_segments:
        if start <= position_1based <= end:
            return offset + (
                position_1based - start if model.strand == "+" else end - position_1based
            )
        offset += end - start + 1
    return None


def project_event_to_cds(event: Mapping[str, object], model: TranscriptModel) -> dict[str, object]:
    """Reconstruct one edited CDS and its missense protein independently of S1."""
    chromosome = canonical_grch38_contig(event["chromosome"])
    position = int(str(event["position_1based"]))
    genomic_ref = str(event["ref"]).upper()
    genomic_alt = str(event["alt"]).upper()
    edit_class = editing_class(genomic_ref, genomic_alt, model.strand)
    base: dict[str, object] = {
        "gene_id": model.gene_id,
        "gene_symbol": model.gene_symbol,
        "transcript_id": model.transcript_id,
        "protein_id": model.protein_id,
        "chromosome": chromosome,
        "position_1based": position,
        "ref": genomic_ref,
        "alt": genomic_alt,
        "strand": model.strand,
        "editing_class": edit_class,
        "genome_build": "GRCh38",
        "annotation_version": "GENCODE_v49",
        "coordinate_system": "genomic_1based_closed;CDS_0based_index",
        "editing_direction_status": (
            "supported_editing_substitution"
            if edit_class != "other"
            else "unsupported_editing_substitution"
        ),
        "reference_protein_id": model.protein_id,
        "reference_protein_fasta": model.reference_protein_fasta,
        "wt_reference_translation_status": model.wt_reference_translation_status,
        "cds_segments_1based_closed": model.cds_segments_1based_closed,
        "cds_fetch_intervals_0based_half_open": (model.cds_fetch_intervals_0based_half_open),
        "sequence_order_rule": model.sequence_order_rule,
    }
    if chromosome != model.chromosome:
        return {**base, "qc_status": "fail", "qc_reason": "chromosome_mismatch"}
    index = cds_index_for_genomic_position(model, position)
    if index is None:
        return {**base, "qc_status": "fail", "qc_reason": "event_outside_cds"}
    transcript_ref = genomic_ref if model.strand == "+" else reverse_complement(genomic_ref)
    transcript_alt = genomic_alt if model.strand == "+" else reverse_complement(genomic_alt)
    if index >= len(model.cds_sequence):
        return {
            **base,
            "qc_status": "fail",
            "qc_reason": "cds_index_out_of_bounds",
        }
    if model.cds_sequence[index].upper() != transcript_ref:
        return {
            **base,
            "transcript_ref": transcript_ref,
            "transcript_alt": transcript_alt,
            "observed_transcript_ref": model.cds_sequence[index].upper(),
            "qc_status": "fail",
            "qc_reason": "cds_reference_mismatch",
        }

    mutant_cds = model.cds_sequence[:index] + transcript_alt + model.cds_sequence[index + 1 :]
    wt_protein = translate_nt(model.cds_sequence)
    mutant_protein = translate_nt(mutant_cds)
    aa_index = index // 3
    wt_aa = wt_protein[aa_index]
    mutant_aa = mutant_protein[aa_index]
    consequence = "synonymous" if wt_aa == mutant_aa else "missense"
    protein_change = f"p.{wt_aa}{aa_index + 1}{mutant_aa}"
    result = {
        **base,
        "cds_index_0based": index,
        "cds_position_1based": index + 1,
        "transcript_ref": transcript_ref,
        "transcript_alt": transcript_alt,
        "hgvsc": f"c.{index + 1}{transcript_ref}>{transcript_alt}",
        "wt_cds": model.cds_sequence,
        "mutant_cds": mutant_cds,
        "wt_protein": wt_protein,
        "mutant_protein": mutant_protein,
        "changed_aa_index_0based": aa_index,
        "changed_aa_position_1based": aa_index + 1,
        "wt_aa": wt_aa,
        "mutant_aa": mutant_aa,
        "academic_id": f"{model.gene_symbol} {chromosome}:{position} {genomic_ref}>{genomic_alt} ({model.strand})",
        "genomic_ref": genomic_ref,
        "genomic_alt": genomic_alt,
        "protein_change": protein_change,
        "hgvsp": protein_change,
        "reading_frame": 0,
        "cds_codon_position_0based": index % 3,
        "transcript_consequence": consequence,
    }
    if wt_aa == mutant_aa:
        return {**result, "qc_status": "fail", "qc_reason": "synonymous"}
    if edit_class == "other":
        return {
            **result,
            "qc_status": "fail",
            "qc_reason": "unsupported_editing_substitution",
        }
    if wt_aa not in ALLOWED_AA or mutant_aa not in ALLOWED_AA:
        return {
            **result,
            "qc_status": "fail",
            "qc_reason": "stop_or_ambiguous_amino_acid",
        }
    return {
        **result,
        "event_id": format_event_id(result),
        "qc_status": "pass",
        "qc_reason": "missense_validated",
    }
