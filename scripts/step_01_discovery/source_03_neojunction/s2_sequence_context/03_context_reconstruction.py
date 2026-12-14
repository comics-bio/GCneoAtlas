# Biological logic | Neojunctions | S2 Sequence reconstruction
# Rebuild the ordered WT and projected transcripts, verify the WT protein first, and locate the
# physical junction within the coding sequence.
# If projection disrupts the start codon, evaluate the documented mutant start alternatives.
# Record frame, premature stop and surveillance risk separately.

"""03: Reconstruct one explicit ORF/frame/NMD context per S1 projection."""

from __future__ import annotations

from importlib import import_module
from typing import Mapping, Sequence

import pandas as pd

_orf = import_module("02_transcript_orf")
GenomicSegment = _orf.GenomicSegment
NovelRegion = _orf.NovelRegion
build_transcript_annotations = _orf.build_transcript_annotations
cds_bounds = _orf.cds_bounds
classify_cds_frame_status = _orf.classify_cds_frame_status
classify_genomic_event_region = _orf.classify_genomic_event_region
classify_nmd_for_mutant_structure = _orf.classify_nmd_for_mutant_structure
derive_novel_region = _orf.derive_novel_region
genomic_coordinate_for_transcript_offset = _orf.genomic_coordinate_for_transcript_offset
mutant_exon_junction_offsets = _orf.mutant_exon_junction_offsets
premature_stop_end0 = _orf.premature_stop_end0
reference_protein_for_transcript = _orf.reference_protein_for_transcript
resolve_event_region_with_translation = _orf.resolve_event_region_with_translation
stop_genomic_trace = _orf.stop_genomic_trace
transcript_offset_for_genomic_coordinate = _orf.transcript_offset_for_genomic_coordinate
transcript_order = _orf.transcript_order
translate_mutant_transcript = _orf.translate_mutant_transcript
wt_translation_parity = _orf.wt_translation_parity

# Additive model annotations; the selected ORF remains one row per reconstruction.
START_CONTEXT_FIELDS = (
    "translation_start_model",
    "translation_start_selection_rule",
    "annotated_start_status",
    "alternative_start_candidate_count",
    "alternative_search_start0",
    "alternative_search_status",
    "wt_kozak_context",
    "wt_kozak_minus3",
    "wt_kozak_plus4",
    "wt_kozak_strength",
    "mut_kozak_context",
    "mut_kozak_minus3",
    "mut_kozak_plus4",
    "mut_kozak_strength",
    "wt_upstream_atg_count",
    "mut_upstream_atg_count",
    "kozak_context_change",
    "kozak_strength_change",
)


def projection_evidence_tier(topology: str) -> str:
    """Classify how directly a reference transcript anchors the neo-SJ."""
    value = str(topology)
    if value == "ES":
        return "tier1_both_annotated_boundaries"
    if value in {"A5.gain", "A5.loss", "A3.gain", "A3.loss"}:
        return "tier2_single_annotated_boundary"
    if value in {"JUNC.WITHIN.EXON", "JUNC.WITHIN.INTRON", "OTHERS"}:
        return "tier3_coordinate_projection_only"
    raise ValueError(f"unsupported Kwok topology for evidence tier: {topology}")


class PhysicalJunctionProvenanceError(ValueError):
    """S1 MUT segments cannot independently reproduce the declared neo-SJ."""


def _integer(value: object, label: str) -> int:
    try:
        return int(str(value))
    except (TypeError, ValueError) as error:
        raise ValueError(f"invalid integer {label}: {value!r}") from error


def _segments_for_role(
    rows: pd.DataFrame,
    sequence_role: str,
    transcript_nt: str,
) -> tuple[GenomicSegment, ...]:
    """Rehydrate one transcript-ordered path from normalized S1 segments."""
    selected = rows.loc[rows["sequence_role"].astype(str).eq(sequence_role)].copy()
    if selected.empty:
        raise ValueError(f"missing {sequence_role} segment provenance")
    selected["_segment_index"] = selected["segment_index_1based"].map(
        lambda value: _integer(value, "segment_index_1based")
    )
    selected = selected.sort_values("_segment_index", kind="stable")
    if selected["_segment_index"].tolist() != list(range(1, len(selected) + 1)):
        raise ValueError(f"non-contiguous {sequence_role} segment indexes")
    segments: list[GenomicSegment] = []
    expected_start0 = 0
    for row in selected.to_dict("records"):
        start0 = _integer(row["transcript_start0"], "transcript_start0")
        end0 = _integer(row["transcript_end0"], "transcript_end0")
        genomic_start = _integer(row["genomic_start_1based"], "genomic_start")
        genomic_end = _integer(row["genomic_end_1based"], "genomic_end")
        length = _integer(row["segment_length_nt"], "segment_length_nt")
        if start0 != expected_start0 or end0 - start0 != length:
            raise ValueError(f"non-contiguous {sequence_role} transcript offsets")
        segment = GenomicSegment(
            genomic_start,
            genomic_end,
            str(row["segment_feature"]),
            str(row["source_feature_type"]),
            str(row["source_feature_id"]),
        )
        if segment.length != length:
            raise ValueError(f"{sequence_role} genomic and transcript lengths differ")
        segments.append(segment)
        expected_start0 = end0
    if expected_start0 != len(str(transcript_nt)):
        raise ValueError(f"{sequence_role} segments do not cover the transcript sequence")
    return tuple(segments)


def _physical_mut_junction_offset0(
    rows: pd.DataFrame,
    mut_segments: tuple[GenomicSegment, ...],
    strand: str,
    intron_start_1based: int,
    intron_end_1based: int,
    mut_cds_start0: int,
    declared_offset0: int,
) -> tuple[int, int]:
    """Derive the MUT neo-SJ from segments before checking S1's declaration."""
    required = {
        "sequence_role",
        "segment_index_1based",
        "genomic_start_1based",
        "genomic_end_1based",
        "strand",
        "segment_length_nt",
        "junction_role",
    }
    missing = sorted(required - set(rows.columns))
    if missing:
        raise PhysicalJunctionProvenanceError(f"MUT segment provenance missing fields: {missing}")
    if strand not in {"+", "-"}:
        raise PhysicalJunctionProvenanceError(f"unsupported transcript strand: {strand!r}")
    mut_rows = rows.loc[rows["sequence_role"].astype(str).eq("MUT_candidate")].copy()
    if len(mut_rows) != len(mut_segments) or mut_rows.empty:
        raise PhysicalJunctionProvenanceError(
            "MUT segment provenance count does not match reconstructed MUT path"
        )
    mut_rows["_segment_index"] = mut_rows["segment_index_1based"].map(
        lambda value: _integer(value, "MUT segment_index_1based")
    )
    mut_rows = mut_rows.sort_values("_segment_index", kind="stable")
    if mut_rows["_segment_index"].tolist() != list(range(1, len(mut_rows) + 1)):
        raise PhysicalJunctionProvenanceError("MUT segment indexes are not contiguous")

    ordered_rows = mut_rows.to_dict("records")
    boundary_indexes: list[int] = []
    for index, (segment_row, segment) in enumerate(zip(ordered_rows, mut_segments, strict=True)):
        row_strand = str(segment_row["strand"])
        if row_strand != strand:
            raise PhysicalJunctionProvenanceError(
                f"MUT segment strand differs from projection strand: {row_strand!r}"
            )
        genomic_start = _integer(segment_row["genomic_start_1based"], "MUT genomic_start")
        genomic_end = _integer(segment_row["genomic_end_1based"], "MUT genomic_end")
        segment_length = _integer(segment_row["segment_length_nt"], "MUT segment_length")
        if (
            genomic_start != segment.start
            or genomic_end != segment.end
            or segment_length != segment.length
        ):
            raise PhysicalJunctionProvenanceError(
                "MUT segment genomic coordinates or length differ from reconstructed path"
            )
        if index:
            previous = ordered_rows[index - 1]
            previous_start = _integer(
                previous["genomic_start_1based"], "previous MUT genomic_start"
            )
            previous_end = _integer(previous["genomic_end_1based"], "previous MUT genomic_end")
            if strand == "+" and previous_end >= genomic_start:
                raise PhysicalJunctionProvenanceError(
                    "plus-strand MUT genomic segments are not in transcript order"
                )
            if strand == "-" and previous_start <= genomic_end:
                raise PhysicalJunctionProvenanceError(
                    "minus-strand MUT genomic segments are not in transcript order"
                )
            is_boundary = (
                previous_end == intron_start_1based - 1 and genomic_start == intron_end_1based + 1
                if strand == "+"
                else previous_start == intron_end_1based + 1
                and genomic_end == intron_start_1based - 1
            )
            if is_boundary:
                boundary_indexes.append(index)
    if len(boundary_indexes) != 1:
        raise PhysicalJunctionProvenanceError(
            f"expected one physical MUT neo-SJ boundary, found {len(boundary_indexes)}"
        )
    boundary_index = boundary_indexes[0]
    physical_offset0 = sum(segment.length for segment in mut_segments[:boundary_index])
    if physical_offset0 <= 0 or physical_offset0 >= sum(segment.length for segment in mut_segments):
        raise PhysicalJunctionProvenanceError("physical MUT neo-SJ boundary is outside transcript")
    expected_roles = {
        boundary_index - 1: "neo_sj_donor_side",
        boundary_index: "neo_sj_acceptor_side",
    }
    for index, segment_row in enumerate(ordered_rows):
        expected_role = expected_roles.get(index, "candidate_flanking_segment")
        if str(segment_row["junction_role"]) != expected_role:
            raise PhysicalJunctionProvenanceError(
                "MUT segment junction_role disagrees with independently derived boundary"
            )
    physical_coding_offset0 = physical_offset0 - mut_cds_start0
    if declared_offset0 != physical_offset0:
        raise PhysicalJunctionProvenanceError(
            "declared mut_junction_offset0 differs from physical MUT segment boundary: "
            f"declared={declared_offset0};physical={physical_offset0}"
        )
    if declared_offset0 - mut_cds_start0 != physical_coding_offset0:
        raise PhysicalJunctionProvenanceError(
            "declared MUT coding junction offset differs from physical boundary"
        )
    return physical_offset0, physical_coding_offset0


def rna_surveillance_prediction(nmd_status: str, orf_status: str) -> str:
    """Keep probabilistic RNA surveillance separate from ORF existence."""
    if orf_status.startswith("nonstop_"):
        return "nonstop_decay_risk"
    if nmd_status == "NMD_trigger":
        return "NMD_possible_trigger"
    if str(nmd_status).startswith("NMD_Escape"):
        return "NMD_likely_escape"
    if nmd_status == "No_PTC":
        return "no_PTC_detected"
    raise ValueError(f"unsupported RNA-surveillance state: {nmd_status};{orf_status}")


def translation_evidence_tier(
    orf_status: str,
    surveillance_prediction: str,
) -> str:
    """Return computational confidence without implying observed translation."""
    if (
        "alternative_start" in orf_status
        or orf_status.startswith("nonstop_")
        or surveillance_prediction
        in {
            "NMD_possible_trigger",
            "nonstop_decay_risk",
        }
    ):
        return "low"
    return "primary"


def derive_sequence_contexts(
    projection_rows: Sequence[Mapping[str, object]],
    segment_provenance: pd.DataFrame,
    feature_index: pd.DataFrame,
    reference_proteins: Mapping[str, str],
    start_audit: list[dict[str, object]] | None = None,
    alternative_candidates: list[dict[str, object]] | None = None,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Translate S1 event×transcript projections into explicit S2 contexts."""
    annotations = build_transcript_annotations(feature_index)
    segment_required = {
        "reconstruction_id",
        "sequence_role",
        "segment_index_1based",
        "segment_feature",
        "source_feature_type",
        "source_feature_id",
        "genomic_start_1based",
        "genomic_end_1based",
        "transcript_start0",
        "transcript_end0",
        "segment_length_nt",
    }
    missing_segments = sorted(segment_required - set(segment_provenance.columns))
    if missing_segments:
        raise ValueError(f"S1 segment provenance missing fields: {missing_segments}")
    segments_by_reconstruction = {
        str(reconstruction_id): rows.copy()
        for reconstruction_id, rows in segment_provenance.groupby("reconstruction_id", sort=False)
    }
    contexts: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    start_audit = [] if start_audit is None else start_audit
    alternative_candidates = [] if alternative_candidates is None else alternative_candidates

    def exclude(row: Mapping[str, object], reason: str, detail: str) -> None:
        start_record["start_audit_status"] = "excluded"
        start_record["qc_reason"] = reason
        if start_record["alternative_search_status"] == "pending_wt_reference_validation":
            start_record["alternative_search_status"] = "not_evaluated_wt_reference_failure"
        exclusions.append(
            {
                "source_id": row["source_id"],
                "event_id": row["event_id"],
                "transcript_id": row["transcript_id"],
                "reconstruction_id": row["reconstruction_id"],
                "neo_sj_gene_lineage_id": row["neo_sj_gene_lineage_id"],
                "projection_model": row["projection_model"],
                "failed_step": "orf_context_reconstruction",
                "qc_reason": reason,
                "exclusion_detail": detail,
            }
        )

    for row in projection_rows:
        start_record = {field: "" for field in START_CONTEXT_FIELDS}
        start_record.update(
            {
                key: row[key]
                for key in ("source_id", "event_id", "transcript_id", "reconstruction_id")
            }
        )
        start_record.update(
            start_audit_status="not_evaluated",
            qc_reason="",
            alternative_start_candidate_count=0,
            alternative_search_status="not_evaluated",
        )
        start_audit.append(start_record)
        transcript_id = str(row["transcript_id"])
        reconstruction_id = str(row["reconstruction_id"])
        annotation = annotations.get(transcript_id)
        if annotation is None:
            exclude(
                row,
                "missing_complete_transcript_annotation",
                "S2 could not resolve the versioned transcript exon/CDS model",
            )
            continue
        if annotation.first_cds_phase != 0:
            exclude(
                row,
                "annotated_cds_start_incomplete",
                f"first CDS phase={annotation.first_cds_phase}; complete start required",
            )
            continue
        if (
            annotation.gene_id != str(row["canonical_gene_id"])
            or annotation.model.chromosome != str(row["chromosome"])
            or annotation.model.strand != str(row["strand"])
        ):
            exclude(
                row,
                "projection_annotation_identity_mismatch",
                "S1 projection and S2 transcript annotation identity differ",
            )
            continue
        segment_rows = segments_by_reconstruction.get(reconstruction_id)
        if segment_rows is None:
            exclude(
                row,
                "missing_segment_provenance",
                "S1 projection has no normalized WT/MUT segment child rows",
            )
            continue
        try:
            wt_transcript_nt = str(row["wt_transcript_nt"]).upper()
            mut_transcript_nt = str(row["mut_transcript_nt"]).upper()
            wt_segments = _segments_for_role(segment_rows, "WT_reference", wt_transcript_nt)
            mut_segments = _segments_for_role(segment_rows, "MUT_candidate", mut_transcript_nt)
            ordered_exons = transcript_order(annotation.model.exons, annotation.model.strand)
            start_coordinate, wt_cds_start0, wt_cds_end0 = cds_bounds(annotation, ordered_exons)
            cds_end_coordinate = genomic_coordinate_for_transcript_offset(
                ordered_exons, wt_cds_end0 - 1, annotation.model.strand
            )
            if cds_end_coordinate is None:
                raise ValueError("annotated CDS end does not map to WT transcript")
            start = _integer(row["intron_start_1based"], "intron_start_1based")
            end = _integer(row["intron_end_1based"], "intron_end_1based")
            donor_coordinate = start - 1 if annotation.model.strand == "+" else end + 1
            acceptor_coordinate = end + 1 if annotation.model.strand == "+" else start - 1
            event_region = classify_genomic_event_region(
                donor_coordinate,
                acceptor_coordinate,
                start_coordinate,
                cds_end_coordinate,
                annotation.model.strand,
            )
            mut_cds_start0 = transcript_offset_for_genomic_coordinate(
                mut_segments, start_coordinate, annotation.model.strand
            )
            # All three reference start-codon bases must survive contiguously.
            start_coordinates = [
                genomic_coordinate_for_transcript_offset(
                    wt_segments, wt_cds_start0 + i, annotation.model.strand
                )
                for i in range(3)
            ]
            mapped_start = [
                transcript_offset_for_genomic_coordinate(
                    mut_segments, coordinate, annotation.model.strand
                )
                if coordinate is not None
                else None
                for coordinate in start_coordinates
            ]
            intact_start = (
                mut_cds_start0 is not None
                and mapped_start == list(range(mut_cds_start0, mut_cds_start0 + 3))
                and mut_transcript_nt[mut_cds_start0 : mut_cds_start0 + 3] == "ATG"
            )
            start_record["annotated_start_status"] = "intact" if intact_start else "disrupted"
            start_record["alternative_search_status"] = (
                "not_needed_intact_start" if intact_start else "pending_wt_reference_validation"
            )
            for role, sequence, offset in (
                ("wt", wt_transcript_nt, wt_cds_start0),
                ("mut", mut_transcript_nt, mut_cds_start0),
            ):
                for field, value in _orf.kozak_annotation(sequence, offset).items():
                    key = (
                        f"{role}_{field}"
                        if field == "upstream_atg_count"
                        else f"{role}_kozak_{field}"
                    )
                    start_record[key] = value
            wt_translation = translate_mutant_transcript(wt_transcript_nt, wt_cds_start0)
            if wt_translation.status != "translated":
                exclude(
                    row,
                    wt_translation.status,
                    "WT transcript does not retain the annotated start codon",
                )
                continue
            if wt_translation.termination_status != "complete_stop":
                exclude(
                    row,
                    "wt_missing_terminal_stop_codon",
                    "Registered WT transcript lacks a complete annotated-start ORF stop",
                )
                continue
            reference_protein = reference_protein_for_transcript(reference_proteins, transcript_id)
            if reference_protein is None:
                exclude(
                    row,
                    "missing_gencode_reference_translation",
                    "No registered GENCODE protein translation matched the transcript ID",
                )
                continue
            parity = wt_translation_parity(wt_translation, reference_protein)
            if parity != "wt_translation_match":
                exclude(
                    row,
                    parity,
                    "WT reference-projected ORF differs from the GENCODE translation",
                )
                continue
            # Rescue only MUT start disruption; WT reference validation remains mandatory.
            if not intact_start:
                search_start0 = (
                    0  # User-defined scope: entire MUT transcript, including its 5-prime leader.
                )
                candidates = _orf.alternative_atg_candidates(mut_transcript_nt, search_start0)
                start_record["alternative_search_start0"] = search_start0
                start_record["alternative_start_candidate_count"] = len(candidates)
                start_record["alternative_search_status"] = (
                    "completed_candidates_found" if candidates else "completed_no_atg"
                )
                for candidate in candidates:
                    alternative_candidates.append(
                        {
                            **{
                                key: row[key]
                                for key in (
                                    "source_id",
                                    "event_id",
                                    "transcript_id",
                                    "reconstruction_id",
                                )
                            },
                            **candidate,
                            "candidate_genomic_coordinate": genomic_coordinate_for_transcript_offset(
                                mut_segments, candidate["candidate_start0"], annotation.model.strand
                            ),
                        }
                    )
                selected = next(
                    (candidate for candidate in candidates if candidate["candidate_selected"]), None
                )
                if selected is None:
                    exclude(
                        row,
                        "no_alternative_atg_in_mut",
                        "MUT annotated start disrupted; no ATG anywhere in MUT in any frame",
                    )
                    continue
                mut_cds_start0 = int(selected["candidate_start0"])
                start_record["translation_start_model"] = "alternative_atg_predicted"
                start_record["translation_start_selection_rule"] = selected["selection_reason"]
                for field, value in _orf.kozak_annotation(
                    mut_transcript_nt, mut_cds_start0
                ).items():
                    key = f"mut_{field}" if field == "upstream_atg_count" else f"mut_kozak_{field}"
                    start_record[key] = value
            else:
                start_record["translation_start_model"] = "annotated_cds"
                start_record["translation_start_selection_rule"] = "retain_intact_annotated_start"
            start_record["kozak_context_change"] = (
                "alternative_start_not_same_locus"
                if not intact_start
                else "unchanged"
                if start_record["wt_kozak_context"] == start_record["mut_kozak_context"]
                else "changed"
            )
            strengths = {"weak": 0, "moderate": 1, "strong": 2}
            wt_strength = strengths.get(start_record["wt_kozak_strength"])
            mut_strength = strengths.get(start_record["mut_kozak_strength"])
            start_record["kozak_strength_change"] = (
                "not_evaluable"
                if wt_strength is None or mut_strength is None
                else "stronger"
                if mut_strength > wt_strength
                else "weaker"
                if mut_strength < wt_strength
                else "unchanged"
            )
            physical_mut_junction_offset0, _physical_coding_offset0 = (
                _physical_mut_junction_offset0(
                    segment_rows,
                    mut_segments,
                    annotation.model.strand,
                    start,
                    end,
                    mut_cds_start0,
                    _integer(row["mut_junction_offset0"], "mut_junction_offset0"),
                )
            )
            mut_translation = translate_mutant_transcript(mut_transcript_nt, mut_cds_start0)
            if mut_translation.status != "translated":
                exclude(
                    row,
                    mut_translation.status,
                    "Mutant transcript does not retain the annotated start codon",
                )
                continue
        except PhysicalJunctionProvenanceError as error:
            exclude(row, "physical_junction_provenance_mismatch", str(error))
            continue
        except (KeyError, TypeError, ValueError) as error:
            exclude(
                row,
                "invalid_orf_context_reconstruction",
                f"{type(error).__name__}:{error}",
            )
            continue

        proteins_differ = wt_translation.protein != mut_translation.protein
        event_region = resolve_event_region_with_translation(event_region, proteins_differ)
        if event_region == "three_prime_utr_only_exclusion":
            exclude(row, event_region, "Neo-SJ changes only the annotated 3-prime UTR")
            continue
        if event_region == "cds_affected" and not proteins_differ:
            exclude(
                row,
                "no_coding_translation_change",
                "CDS-overlapping neo-SJ does not change annotated ORF translation",
            )
            continue

        try:
            frame_status = classify_cds_frame_status(
                wt_translation,
                mut_translation,
                wt_segments,
                mut_segments,
                annotation.model.strand,
                wt_cds_start0,
                mut_cds_start0,
                physical_mut_junction_offset0,
                cds_end_coordinate,
                alternative_start=not intact_start,
            )
        except ValueError as error:
            if intact_start:
                raise
            exclude(row, "alternative_start_frame_not_evaluable", str(error))
            continue
        frame_preserved = frame_status == "in_frame"
        if event_region == "five_prime_utr_only_audit" and not proteins_differ:
            novel_region = NovelRegion(0, 0, "not_applicable_utr_only")
        else:
            novel_region = derive_novel_region(
                wt_translation.protein,
                mut_translation.protein,
                frame_preserved,
            )
        has_novel_interval = bool(proteins_differ and novel_region.end0 > novel_region.start0)
        novel_start = novel_region.start0 + 1 if has_novel_interval else ""
        novel_end = novel_region.end0 if has_novel_interval else ""
        start_kind = "annotated" if intact_start else "alternative"
        termination = (
            "complete" if mut_translation.termination_status == "complete_stop" else "nonstop"
        )
        orf_status = f"{termination}_{start_kind}_start_orf"
        mut_stop_locus = stop_genomic_trace(
            mut_segments, mut_translation.stop_codon_start0, annotation.model.strand
        )
        wt_stop_locus = stop_genomic_trace(
            wt_segments, wt_translation.stop_codon_start0, annotation.model.strand
        )
        if orf_status.startswith("nonstop_"):
            nmd_status = "not_applicable_nonstop_orf"
        else:
            mut_stop_reference_offset0 = (
                None
                if mut_stop_locus is None
                else transcript_offset_for_genomic_coordinate(
                    wt_segments, mut_stop_locus[0], annotation.model.strand
                )
            )
            premature_stop = premature_stop_end0(
                wt_translation,
                mut_translation,
                wt_stop_locus,
                mut_stop_locus,
                mut_stop_reference_offset0,
            )
            junctions = mutant_exon_junction_offsets(
                mut_segments,
                annotation.model.strand,
                physical_mut_junction_offset0,
            )
            nmd_status, _last_junction0 = classify_nmd_for_mutant_structure(
                premature_stop,
                junctions,
                mut_translation.stop_codon_start0,
            )
        surveillance = rna_surveillance_prediction(nmd_status, orf_status)
        evidence_tier = translation_evidence_tier(orf_status, surveillance)
        tier = str(row.get("projection_evidence_tier", "")).strip()
        if not tier:
            tier = projection_evidence_tier(str(row["kwok_topology"]))
        contexts.append(
            {
                **dict(row),
                **{field: start_record[field] for field in START_CONTEXT_FIELDS},
                "projection_evidence_tier": tier,
                "event_region_status": event_region,
                "wt_cds_start0": wt_cds_start0,
                "mut_cds_start0": mut_cds_start0,
                "wt_cds_end0": wt_cds_end0,
                "first_cds_phase": annotation.first_cds_phase,
                "wt_translation_status": parity,
                "wt_protein": wt_translation.protein,
                "mut_protein": mut_translation.protein,
                "wt_coding_nt": wt_translation.coding_nt,
                "mut_coding_nt": mut_translation.coding_nt,
                "frame_status": frame_status,
                "novel_aa_start_1based": novel_start,
                "novel_aa_end_1based": novel_end,
                "novel_region_class": novel_region.overlap_class,
                "orf_status": orf_status,
                "nmd_status": nmd_status,
                "rna_surveillance_prediction": surveillance,
                "translation_evidence_tier": evidence_tier,
            }
        )
        start_record["start_audit_status"] = "context_accepted"
    return contexts, exclusions
