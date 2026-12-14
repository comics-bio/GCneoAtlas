#!/usr/bin/env python3
# Biological logic | SNVs and indels | S2 Sequence reconstruction
# Apply the coding HGVS change on the selected transcript, translate the altered CDS and check
# the resulting protein effect against the annotated missense or indel.
# Preserve changed amino acid bounds and stop evidence.
# Unresolved effects must remain auditable reconstruction failures.


"""Apply coding HGVS changes and reconstruct SNV/INDEL protein effects.

This numbered component is private to the sequence-context stage.
"""

from __future__ import annotations


import re

from dataclasses import dataclass

from Bio.Seq import Seq

MINIGENE_FLANK_NT = 90


TRANSCRIPT_EFFECT_RESCUE_HOTSPOTS = {
    "RAD50|p.K722Rfs*14",
}


@dataclass
class TranscriptModel:
    transcript_id: str
    transcript_base: str
    transcript_name: str
    transcript_type: str
    transcript_tags: str
    transcript_mane_status: str
    gene_id: str
    gene_symbol: str
    strand: str
    exons: list[tuple[int, int]]
    cds_segments: list[tuple[int, int]]
    exon_tx_ranges: list[tuple[int, int]]
    cds_start_tx: int
    cds_end_tx: int
    sequence: str


def coding_hgvsc(value: object) -> str:
    """Return the coding HGVS component without its transcript prefix."""
    text = str(value or "").strip()
    coding = text.rsplit(":", 1)[-1]
    if not coding.startswith("c."):
        raise ValueError(f"Unsupported non-coding HGVSc: {text}")
    return coding


def readable_hgvsc(gene_symbol: object, value: object) -> str:
    """Render the review-facing gene plus coding-change label."""
    gene = str(gene_symbol or "").strip().upper()
    if not gene:
        raise ValueError("Missing gene_symbol for readable HGVSc")
    return f"{gene} {coding_hgvsc(value)}"


def protein_change_position(protein_change: object) -> int:
    """Return the first affected 1-based amino-acid position."""
    match = re.match(r"^p\.[A-Z*]([1-9]\d*)", str(protein_change or "").strip())
    if not match:
        raise ValueError(f"Unsupported protein change position: {protein_change}")
    return int(match.group(1))


def reference_guided_proteins(
    reference_protein: str,
    mutant_cds: str,
    protein_change: str,
    translation_table: int = 1,
) -> tuple[str, str, bool]:
    """Keep the authoritative WT prefix and translate the altered CDS tail."""
    wt_protein = str(reference_protein or "").rstrip("*")
    if not wt_protein:
        raise ValueError("Missing ENST reference protein")
    position = protein_change_position(protein_change)
    if position > len(wt_protein):
        raise ValueError(
            f"Protein change position {position} exceeds ENST protein length {len(wt_protein)}"
        )
    codon_start = (position - 1) * 3
    if codon_start >= len(mutant_cds):
        raise ValueError(f"Protein change codon starts outside mutant CDS: {protein_change}")
    altered_tail = mutant_cds[codon_start:]
    complete_tail = altered_tail[: len(altered_tail) - len(altered_tail) % 3]
    if not complete_tail:
        raise ValueError(f"Mutant CDS has no complete altered codon: {protein_change}")
    translated_tail = str(Seq(complete_tail).translate(table=translation_table))
    stop_found = "*" in translated_tail
    translated_tail = translated_tail.split("*", 1)[0]
    mutant_protein = wt_protein[: position - 1] + translated_tail
    return wt_protein, mutant_protein, stop_found


def transcript_review_chain(
    gene_symbol: str,
    transcript_id_input: str,
    transcript_id_gencode: str,
    transcript_name_gencode: str,
    mane_status: str,
    hgvsc: str,
    hgvsp: str,
) -> str:
    isoform_id = transcript_id_gencode or transcript_id_input or "transcript_id_missing"
    isoform_symbol = transcript_name_gencode or "transcript_symbol_missing"
    return (
        f"{gene_symbol} -> {isoform_symbol} ({isoform_id}; "
        f"source_ENST={transcript_id_input or 'missing'}; "
        f"MANE={mane_status or 'unknown'}) -> {hgvsc or 'HGVSc_missing'} "
        f"-> {hgvsp or 'HGVSp_missing'}"
    )


def parse_hgvsc(value: str):
    text = str(value or "").strip()
    if ":" in text:
        text = text.rsplit(":", 1)[1]
    text = text.replace("(", "").replace(")", "")
    patterns = [
        (
            "delins",
            re.compile(r"^c\.(\d+)(?:_(\d+))?delins([ACGT]+)$"),
        ),
        (
            "substitution",
            re.compile(r"^c\.(\d+)([ACGT])>([ACGT])$"),
        ),
        (
            "insertion",
            re.compile(r"^c\.(\d+)_(\d+)ins([ACGT]+)$"),
        ),
        (
            "deletion",
            re.compile(r"^c\.(\d+)(?:_(\d+))?del([ACGT]*)$"),
        ),
        (
            "duplication",
            re.compile(r"^c\.(\d+)(?:_(\d+))?dup([ACGT]*)$"),
        ),
    ]
    for operation, pattern in patterns:
        match = pattern.fullmatch(text)
        if match:
            return operation, match.groups(), text
    return None, (), text


def apply_hgvsc(model: TranscriptModel, hgvsc: str):
    operation, groups, normalized = parse_hgvsc(hgvsc)
    if operation is None:
        return None, "unsupported_or_non_coding_HGVSc", normalized
    coding = model.sequence[model.cds_start_tx :]
    if operation == "substitution":
        pos, ref, alt = groups
        start = int(pos) - 1
        end = start + 1
        if start < 0 or end > len(coding):
            return None, "HGVSc_coordinate_out_of_bounds", normalized
        if coding[start:end] != ref:
            return None, "HGVSc_REF_mismatch", normalized
        mutant = coding[:start] + alt + coding[end:]
    elif operation == "insertion":
        left, right, inserted = groups
        left_i, right_i = int(left), int(right)
        if right_i != left_i + 1:
            return None, "non_adjacent_HGVSc_insertion", normalized
        if left_i < 1 or right_i > len(coding):
            return None, "HGVSc_coordinate_out_of_bounds", normalized
        start = left_i
        end = start
        mutant = coding[:start] + inserted + coding[start:]
    else:
        start_text, end_text, sequence = groups
        start = int(start_text) - 1
        end = int(end_text or start_text)
        if start < 0 or end <= start or end > len(coding):
            return None, "HGVSc_coordinate_out_of_bounds", normalized
        observed = coding[start:end]
        if sequence and observed != sequence:
            return None, "HGVSc_REF_mismatch", normalized
        if operation == "deletion":
            mutant = coding[:start] + coding[end:]
        elif operation == "duplication":
            mutant = coding[:end] + observed + coding[end:]
        else:
            mutant = coding[:start] + sequence + coding[end:]
    return (
        {
            "operation": operation,
            "normalized_hgvsc": normalized,
            "coding_start_zero": start,
            "coding_end_zero": end,
            "wt_coding_context": coding,
            "mut_coding_context": mutant,
            "wt_transcript": model.sequence,
            "mut_transcript": (model.sequence[: model.cds_start_tx] + mutant),
            "tx_variant_start": model.cds_start_tx + start,
            "tx_variant_end": model.cds_start_tx + end,
        },
        "",
        normalized,
    )


def translate_with_stop(sequence: str, translation_table: int = 1) -> tuple[str, bool]:
    """Translate complete codons and stop at the first termination codon."""
    complete_sequence = sequence[: len(sequence) - len(sequence) % 3]
    translated = str(Seq(complete_sequence).translate(table=translation_table))
    if "*" in translated:
        return translated.split("*", 1)[0], True
    return translated, False


def common_prefix_length(a: str, b: str) -> int:
    i = 0
    while i < min(len(a), len(b)) and a[i] == b[i]:
        i += 1
    return i


def common_suffix_length(a: str, b: str, prefix: int) -> int:
    i = 0
    max_len = min(len(a), len(b)) - prefix
    while i < max_len and a[-1 - i] == b[-1 - i]:
        i += 1
    return i


def hamming_distance(a: str, b: str) -> int | None:
    if len(a) != len(b):
        return None
    return sum(left != right for left, right in zip(a, b))


def _inframe_expected(protein_change: str, wt: str) -> tuple[str | None, bool, int | None]:
    """Return the exact HGVSp-implied mutant for supported in-frame forms."""
    single_del = re.fullmatch(r"p\.([A-Z])([1-9]\d*)del", protein_change)
    range_del = re.fullmatch(r"p\.([A-Z])([1-9]\d*)_([A-Z])([1-9]\d*)del", protein_change)
    insertion = re.fullmatch(
        r"p\.([A-Z])([1-9]\d*)_([A-Z])([1-9]\d*)ins([A-Z]+)",
        protein_change,
    )
    duplication = re.fullmatch(
        r"p\.([A-Z])([1-9]\d*)(?:_([A-Z])([1-9]\d*))?dup",
        protein_change,
    )
    delins = re.fullmatch(
        r"p\.([A-Z])([1-9]\d*)(?:_([A-Z])([1-9]\d*))?delins([A-Z]+)",
        protein_change,
    )
    if single_del:
        start = end = int(single_del.group(2))
        wt_ok = start <= len(wt) and wt[start - 1] == single_del.group(1)
        return wt[: start - 1] + wt[end:], wt_ok, start
    if range_del:
        start, end = int(range_del.group(2)), int(range_del.group(4))
        wt_ok = (
            start <= end <= len(wt)
            and wt[start - 1] == range_del.group(1)
            and wt[end - 1] == range_del.group(3)
        )
        return wt[: start - 1] + wt[end:], wt_ok, start
    if insertion:
        left, right = int(insertion.group(2)), int(insertion.group(4))
        wt_ok = (
            right == left + 1
            and right <= len(wt)
            and wt[left - 1] == insertion.group(1)
            and wt[right - 1] == insertion.group(3)
        )
        return wt[:left] + insertion.group(5) + wt[left:], wt_ok, left + 1
    if duplication:
        start = int(duplication.group(2))
        end = int(duplication.group(4) or duplication.group(2))
        end_aa = duplication.group(3) or duplication.group(1)
        wt_ok = (
            start <= end <= len(wt)
            and wt[start - 1] == duplication.group(1)
            and wt[end - 1] == end_aa
        )
        return wt[:end] + wt[start - 1 : end] + wt[end:], wt_ok, start
    if delins:
        start = int(delins.group(2))
        end = int(delins.group(4) or delins.group(2))
        end_aa = delins.group(3) or delins.group(1)
        replacement = delins.group(5)
        wt_ok = (
            start <= end <= len(wt) and wt[start - 1] == delins.group(1) and wt[end - 1] == end_aa
        )
        return wt[: start - 1] + replacement + wt[end:], wt_ok, start
    return None, False, None


def protein_effect_audit(protein_change: str, wt: str, mut: str) -> dict[str, object]:
    """Validate translated proteins against route-specific short HGVSp."""
    prefix = common_prefix_length(wt, mut)
    suffix = common_suffix_length(wt, mut, prefix)
    frameshift = re.fullmatch(r"p\.([A-Z])([1-9]\d*)([A-Z])fs\*([1-9]\d*)", protein_change)
    missense = re.fullmatch(r"p\.([A-Z])([1-9]\d*)([A-Z])", protein_change)
    stop_gain = re.fullmatch(r"p\.([A-Z])([1-9]\d*)\*", protein_change)
    inframe_expected, inframe_wt_ok, inframe_position = _inframe_expected(protein_change, wt)

    expected_position: int | None = None
    expected_wt_ok = False
    expected_mut_ok = False
    expected_fs_stop_distance: int | str = ""
    actual_fs_stop_distance: int | str = ""
    fs_stop_distance_ok = True

    if frameshift:
        route = "frameshift"
        expected_position = int(frameshift.group(2))
        expected_wt_ok = expected_position <= len(wt) and wt[
            expected_position - 1
        ] == frameshift.group(1)
        expected_mut_ok = expected_position <= len(mut) and mut[
            expected_position - 1
        ] == frameshift.group(3)
        expected_fs_stop_distance = int(frameshift.group(4))
        actual_fs_stop_distance = len(mut) - expected_position + 2
        fs_stop_distance_ok = actual_fs_stop_distance == expected_fs_stop_distance
        suffix = 0
    elif missense:
        route = "missense"
        expected_position = int(missense.group(2))
        expected_wt_ok = expected_position <= len(wt) and wt[
            expected_position - 1
        ] == missense.group(1)
        expected_mut_ok = (
            expected_position <= len(mut)
            and mut[expected_position - 1] == missense.group(3)
            and len(wt) == len(mut)
            and sum(left != right for left, right in zip(wt, mut)) == 1
        )
    elif stop_gain:
        route = "stop_gain_no_novel_amino_acid"
        expected_position = int(stop_gain.group(2))
        expected_wt_ok = expected_position <= len(wt) and wt[
            expected_position - 1
        ] == stop_gain.group(1)
    elif inframe_expected is not None:
        route = "inframe_indel"
        expected_position = inframe_position
        expected_wt_ok = inframe_wt_ok
        expected_mut_ok = inframe_wt_ok and mut == inframe_expected
    else:
        route = "other_review_required"

    expected_change_start = expected_position - 1 if expected_position else None
    return {
        "effect_route": route,
        "common_prefix_aa": prefix,
        "common_suffix_aa": suffix,
        "wt_changed_end_aa": len(wt) - suffix,
        "mut_changed_end_aa": len(mut) - suffix,
        "expected_position_aa": expected_position or "",
        "expected_wt_aa_matches": expected_wt_ok,
        "expected_mut_aa_matches": expected_mut_ok,
        "protein_change_position_consistent": (
            expected_change_start is None or prefix == expected_change_start
        ),
        "frameshift_expected_stop_distance_from_hgvsp": expected_fs_stop_distance,
        "frameshift_actual_stop_distance_from_translation": actual_fs_stop_distance,
        "frameshift_stop_distance_matches_hgvsp": fs_stop_distance_ok,
    }


# Public scientific name retained for the pre-refactor focused tests.
audit_protein_effect = protein_effect_audit


def resolve_transcript_by_effect(row: dict, models: dict, translation_table: int = 1):
    candidates = []
    for model in models.values():
        if model.gene_symbol != row["gene_symbol"] or model.transcript_type != "protein_coding":
            continue
        applied, _, _ = apply_hgvsc(model, row["hgvsc"])
        if applied is None:
            continue
        wt_protein, _ = translate_with_stop(applied["wt_coding_context"], translation_table)
        mut_protein, mut_stop_found = translate_with_stop(
            applied["mut_coding_context"], translation_table
        )
        effect = protein_effect_audit(
            row["protein_change"],
            wt_protein,
            mut_protein,
        )
        if (
            not effect["expected_wt_aa_matches"]
            or not effect["expected_mut_aa_matches"]
            or not effect["protein_change_position_consistent"]
        ):
            continue
        if effect["effect_route"] == "frameshift" and (
            not mut_stop_found or not effect["frameshift_stop_distance_matches_hgvsp"]
        ):
            continue
        candidates.append(model)
    if len(candidates) == 1:
        return (
            candidates[0],
            "resolved_unique_transcript_by_hgvsc_hgvsp",
            1,
        )
    if not candidates:
        return None, "no_effect_concordant_gencode_v49_transcript", 0
    return None, "ambiguous_effect_concordant_gencode_v49_transcripts", len(candidates)


def context_crosses_exon(model: TranscriptModel, start: int, end: int) -> bool:
    overlaps = 0
    for exon_start, exon_end in model.exon_tx_ranges:
        if start < exon_end and end > exon_start:
            overlaps += 1
    return overlaps > 1


def reconstruct_records(records, models, translation_table: int = 1):
    audit_rows = []
    contexts = []
    successful = []
    for index, row in enumerate(records, 1):
        transcript = row["transcript_id"]
        base = transcript.split(".", 1)[0]
        model = models.get(base)
        transcript_resolution_status = "source_transcript_matched_gencode_v49" if model else ""
        transcript_resolution_candidates = 1 if model else 0
        if transcript and model is None and row["hotspot_id"] in TRANSCRIPT_EFFECT_RESCUE_HOTSPOTS:
            (
                model,
                transcript_resolution_status,
                transcript_resolution_candidates,
            ) = resolve_transcript_by_effect(row, models, translation_table)
        audit = {
            "reconstruction_id": f"RECON{index:06d}",
            **row,
            "source_gene_symbol": row["gene_symbol"],
            "canonical_gene_id": model.gene_id if model else "",
            "canonical_gene_symbol": model.gene_symbol if model else "",
            "gene_symbol": model.gene_symbol if model else row["gene_symbol"],
            "source_hotspot_id": row["hotspot_id"],
            "canonical_hotspot_id": (
                f"{model.gene_symbol}|{row['protein_change']}" if model else ""
            ),
            "transcript_id_input": transcript,
            "transcript_id_gencode_v49": model.transcript_id if model else "",
            "transcript_isoform_id_input": transcript,
            "transcript_isoform_id_gencode_v49": (model.transcript_id if model else ""),
            "transcript_isoform_symbol_gencode_v49": (model.transcript_name if model else ""),
            "transcript_biotype_gencode_v49": (model.transcript_type if model else ""),
            "transcript_tags_gencode_v49": (model.transcript_tags if model else ""),
            "transcript_mane_status_gencode_v49": (model.transcript_mane_status if model else ""),
            "transcript_version_changed": bool(
                model and transcript and transcript != model.transcript_id
            ),
            "transcript_resolution_status": transcript_resolution_status,
            "n_transcript_resolution_candidates": (transcript_resolution_candidates),
            "gencode_gene_symbol": model.gene_symbol if model else "",
            "transcript_strand": model.strand if model else "",
            "gene_transcript_hgvsc_hgvsp_chain": transcript_review_chain(
                row["gene_symbol"],
                transcript,
                model.transcript_id if model else "",
                model.transcript_name if model else "",
                model.transcript_mane_status if model else "",
                row["hgvsc"],
                row["hgvsp"] or row["protein_change"],
            ),
        }
        if not transcript:
            audit.update(
                {
                    "sequence_reconstruction_status": "review_required",
                    "sequence_reconstruction_reason": "missing_transcript_id",
                }
            )
            audit_rows.append(audit)
            continue
        if model is None:
            audit.update(
                {
                    "sequence_reconstruction_status": "review_required",
                    "sequence_reconstruction_reason": (
                        transcript_resolution_status
                        or "transcript_not_found_or_no_complete_CDS_in_gencode_v49"
                    ),
                }
            )
            audit_rows.append(audit)
            continue
        applied, reason, normalized_hgvsc = apply_hgvsc(model, row["hgvsc"])
        audit["normalized_hgvsc"] = normalized_hgvsc
        if applied is None:
            audit.update(
                {
                    "sequence_reconstruction_status": "review_required",
                    "sequence_reconstruction_reason": reason,
                }
            )
            audit_rows.append(audit)
            continue
        wt_protein, wt_stop_found = translate_with_stop(
            applied["wt_coding_context"], translation_table
        )
        mut_protein, mut_stop_found = translate_with_stop(
            applied["mut_coding_context"], translation_table
        )
        effect = protein_effect_audit(row["protein_change"], wt_protein, mut_protein)
        audit.update(effect)
        audit["wt_stop_codon_found"] = wt_stop_found
        audit["mut_stop_codon_found"] = mut_stop_found
        if (
            not effect["expected_wt_aa_matches"]
            or not effect["expected_mut_aa_matches"]
            or not effect["protein_change_position_consistent"]
        ):
            audit.update(
                {
                    "sequence_reconstruction_status": "review_required",
                    "sequence_reconstruction_reason": "HGVSp_translation_mismatch",
                }
            )
            audit_rows.append(audit)
            continue
        if effect["effect_route"] == "stop_gain_no_novel_amino_acid":
            status = "sequence_reconstructed_no_peptide"
            reason = "stop_gain_has_no_novel_mutant_amino_acid"
        elif effect["effect_route"] == "frameshift" and not mut_stop_found:
            status = "review_required"
            reason = "frameshift_stop_not_found_in_transcript"
        elif (
            effect["effect_route"] == "frameshift"
            and not effect["frameshift_stop_distance_matches_hgvsp"]
        ):
            status = "review_required"
            reason = "frameshift_stop_distance_mismatch"
        elif effect["effect_route"] == "other_review_required":
            status = "review_required"
            reason = "unsupported_protein_effect_for_peptide_generation"
        else:
            status = "sequence_reconstructed_peptide_eligible"
            reason = ""
        audit.update(
            {
                "sequence_reconstruction_status": status,
                "sequence_reconstruction_reason": reason,
                "wt_protein_length": len(wt_protein),
                "mut_protein_length": len(mut_protein),
                "wt_protein_sequence": wt_protein,
                "mut_protein_sequence": mut_protein,
                "wt_coding_sequence": applied["wt_coding_context"],
                "mut_coding_sequence": applied["mut_coding_context"],
            }
        )
        audit_rows.append(audit)
        tx_start = applied["tx_variant_start"]
        tx_end = applied["tx_variant_end"]
        context_start = max(0, tx_start - MINIGENE_FLANK_NT)
        context_end = min(
            len(model.sequence),
            tx_end + MINIGENE_FLANK_NT,
        )
        mut_delta = len(applied["mut_transcript"]) - len(applied["wt_transcript"])
        mut_context_end = min(
            len(applied["mut_transcript"]),
            context_end + mut_delta,
        )
        prefix = effect["common_prefix_aa"]
        mut_changed_end = effect["mut_changed_end_aa"]
        wt_changed_end = effect["wt_changed_end_aa"]
        wt_reference_context_nt = model.sequence[context_start:context_end]
        mut_context_nt = applied["mut_transcript"][context_start:mut_context_end]
        wt_protein_context = wt_protein[
            max(0, prefix - 30) : min(len(wt_protein), wt_changed_end + 30)
        ]
        mut_protein_context = mut_protein[
            max(0, prefix - 30) : min(len(mut_protein), mut_changed_end + 30)
        ]
        is_snv = row["dna_variant_type"] == "SNV" and effect["effect_route"] == "missense"
        is_frameshift = effect["effect_route"] == "frameshift"
        context_row = {
            "reconstruction_id": audit["reconstruction_id"],
            "source": row["source"],
            "hotspot_id": row["hotspot_id"],
            "source_hotspot_id": row["hotspot_id"],
            "canonical_hotspot_id": audit["canonical_hotspot_id"],
            "source_gene_symbol": row["gene_symbol"],
            "canonical_gene_id": model.gene_id,
            "canonical_gene_symbol": model.gene_symbol,
            "gene_symbol": model.gene_symbol,
            "protein_change": row["protein_change"],
            "event_id": row["event_id"],
            "transcript_id_input": transcript,
            "transcript_id_gencode_v49": model.transcript_id,
            "transcript_isoform_id_input": transcript,
            "transcript_isoform_id_gencode_v49": model.transcript_id,
            "transcript_isoform_symbol_gencode_v49": model.transcript_name,
            "transcript_biotype_gencode_v49": model.transcript_type,
            "transcript_tags_gencode_v49": model.transcript_tags,
            "transcript_mane_status_gencode_v49": model.transcript_mane_status,
            "transcript_strand": model.strand,
            "hgvsc": row["hgvsc"],
            "hgvsp": row["hgvsp"],
            "gene_transcript_hgvsc_hgvsp_chain": (audit["gene_transcript_hgvsc_hgvsp_chain"]),
            "dna_variant_type": row["dna_variant_type"],
            "effect_route": effect["effect_route"],
            "minigene_flank_nt_each_side": MINIGENE_FLANK_NT,
            "wt_reference_context_nt": wt_reference_context_nt,
            "mut_minigene_context_nt": mut_context_nt,
            "experimental_wt_control_nt": (wt_reference_context_nt if is_snv else ""),
            "experimental_wt_control_aa": (wt_protein_context if is_snv else ""),
            "experimental_wt_control_policy": (
                "SNV_same_transcript_context_single_nt_and_single_aa_difference"
                if is_snv
                else (
                    "NULL_frameshift_no_one_to_one_wt_control"
                    if is_frameshift
                    else "review_non_SNV_non_frameshift"
                )
            ),
            "snv_context_nt_hamming_distance": (
                hamming_distance(wt_reference_context_nt, mut_context_nt) if is_snv else ""
            ),
            "snv_context_aa_hamming_distance": (
                hamming_distance(wt_protein_context, mut_protein_context) if is_snv else ""
            ),
            "frameshift_wt_upstream_reference_aa": (
                wt_protein[max(0, prefix - 30) : prefix] if is_frameshift else ""
            ),
            "context_crosses_exon_boundary": context_crosses_exon(
                model, context_start, context_end
            ),
            "left_context_truncated": context_start == 0,
            "right_context_truncated": context_end == len(model.sequence),
            "context_definition": (
                "mature_transcript_order_upstream_target_downstream;"
                "adjacent_exons_spliced_without_intronic_sequence"
            ),
            "wt_reference_protein_context_aa": wt_protein_context,
            "mut_protein_context_aa": mut_protein_context,
            "sequence_reconstruction_status": status,
        }
        contexts.append(context_row)
        if status == "sequence_reconstructed_peptide_eligible":
            successful.append(
                {
                    **audit,
                    "wt_protein": wt_protein,
                    "mut_protein": mut_protein,
                    "wt_coding_sequence": applied["wt_coding_context"],
                    "mut_coding_sequence": applied["mut_coding_context"],
                }
            )
    return audit_rows, contexts, successful
