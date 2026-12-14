# Biological logic | Retained introns | S2 Sequence reconstruction
# Validate direct annotated RI coding sequence or the constrained spliced-template
# reconstruction.
# Check the reference translation and locate the retained interval relative to the CDS.
# Retention restricted to untranslated sequence cannot supply an intron-derived coding window.

"""Validate actual RI CDS or constrained projected ORF before peptide generation."""

import json
from Bio.Seq import Seq

# =============================================================================
# Parameters
# =============================================================================
PROJECTION_MODEL = "annotated_RI_isoform_with_explicit_CDS_provenance"
ANNOTATED_UTR_MODE = "annotated_RI_CDS_does_not_overlap_retained_intron"
ANNOTATED_CDS_MODE = "direct_annotated_RI_CDS_without_required_spliced_ORF"
ORF_AUDIT_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "reconstruction_id",
    "reference_template_transcript_id",
    "ri_orf_model_status",
    "ri_retention_coding_status",
    "ri_annotated_cds_translation_status",
    "ri_orf_audit_detail",
)


def annotated_cds_translation(projection, biology):
    """Use the retained ENST's own CDS, respecting strand and its first phase."""
    context = json.loads(projection["projection_context"])
    cds = context["annotated_ri_cds"]
    if not cds:
        return None
    segments = [
        {**s, "start": s["start_1based"], "end": s["end_1based"]}
        for s in json.loads(projection["mut_segment_trace"])
    ]
    strand = projection["strand"]
    offsets = []
    for segment in cds:
        a = segment["start"] if strand == "+" else segment["end"]
        b = segment["end"] if strand == "+" else segment["start"]
        start = biology.transcript_offset_for_coordinate(segments, a, strand)
        end = biology.transcript_offset_for_coordinate(segments, b, strand)
        if start is None or end is None:
            raise ValueError("Annotated CDS coordinate absent from actual RI transcript")
        offsets.append((start, end + 1))
    first_phase = int(cds[0]["phase"])
    nt = projection["mut_transcript_nt"]
    assembled = "".join(nt[a:b] for a, b in offsets)[first_phase:]
    start0 = offsets[0][0] + first_phase
    translated = biology.translate_from_annotated_start(nt, start0)
    if (
        len(assembled) % 3
        or translated["status"] != "translated"
        or translated["coding_nt"] != assembled
    ):
        raise ValueError("Actual RI CDS annotation and start-to-stop translation disagree")
    if str(Seq(assembled).translate()) != translated["protein"]:
        raise ValueError("Actual RI annotated CDS does not reproduce translated protein")
    translated["annotated_cds_start0"] = start0
    return translated


def direct_annotated_context(projection, own, biology):
    """Map RI nucleotides into the actual CDS; do not invent a paired WT ORF."""
    metadata = json.loads(projection["projection_context"])
    start0 = own["annotated_cds_start0"]
    ri_start = max(0, metadata["ri_entry_transcript_offset0"] - start0)
    ri_end = min(len(own["coding_nt"]), metadata["ri_exit_transcript_offset0"] - start0)
    assert 0 <= ri_start < ri_end <= len(own["coding_nt"])
    aa_start = ri_start // 3 + 1
    aa_end = (ri_end + 2) // 3
    metadata["ri_boundary_coding_offsets0"] = [
        value - start0
        for value in [
            metadata["ri_entry_transcript_offset0"],
            metadata["ri_exit_transcript_offset0"],
        ]
        if start0 < value < start0 + len(own["coding_nt"])
    ]
    metadata["ri_coding_start0"] = ri_start
    metadata["ri_coding_end0"] = ri_end
    metadata["paired_WT_ORF_status"] = "not_available_no_compatible_spliced_CDS"
    metadata["region_definition"] = "codons_overlapping_retained_intron_not_proteome_novelty"
    trace = [
        {**s, "start": s["start_1based"], "end": s["end_1based"]}
        for s in json.loads(projection["mut_segment_trace"])
    ]
    junctions = biology.mutant_exon_junction_offsets(trace, projection["strand"])
    nmd, _ = biology.nmd_prediction(own["stop_codon_end0"], own["stop_codon_start0"], junctions)
    row = {
        key: projection[key] for key in biology.contracts.S2_CONTEXT_COLUMNS if key in projection
    }
    row.update(
        projection_context=json.dumps(metadata, separators=(",", ":"), sort_keys=True),
        event_region_status="retained_intron_overlaps_annotated_CDS",
        frame_status="annotated_CDS_no_paired_WT_frame",
        reading_frame="annotated_CDS_no_paired_WT_frame",
        novel_aa_start_1based=aa_start,
        novel_aa_end_1based=aa_end,
        novel_region_class="annotated_RI_coding_region",
        orf_status=own["termination_status"],
        nmd_status=nmd,
        rna_surveillance_prediction="nmd_risk"
        if nmd == "NMD_trigger"
        else "no_blocking_nmd_prediction",
        translation_evidence_tier="annotated_CDS_sequence_not_observed_translation",
        mut_cds_start0=start0,
        wt_cds_start0="",
        wt_cds_end0="",
        first_cds_phase=int(metadata["annotated_ri_cds"][0]["phase"]),
        wt_translation_status="not_available_no_compatible_spliced_CDS",
        context_type="splicing_retained_intron",
        orf_start_aa_1based=1,
        orf_end_aa_1based=len(own["protein"]),
        target_position_aa_1based=f"{aa_start}-{aa_end}",
        reference_sequence="",
        altered_sequence=own["protein"],
        reference_coding_sequence="",
        altered_coding_sequence=own["coding_nt"],
        context_qc_status="pass",
        sequence_sha256="not_computed",
    )
    assert set(row) == set(biology.contracts.S2_CONTEXT_COLUMNS)
    provenance = []
    for role, field in [
        ("counterfactual_spliced_RNA_no_WT_ORF", "wt_segment_trace"),
        ("MUT_candidate", "mut_segment_trace"),
    ]:
        for index, s in enumerate(json.loads(projection[field]), start=1):
            provenance.append(
                dict(
                    source_id="RI",
                    event_id=projection["event_id"],
                    reconstruction_id=projection["reconstruction_id"],
                    transcript_id=projection["transcript_id"],
                    sequence_role=role,
                    segment_index_1based=index,
                    segment_feature=s["feature"],
                    genomic_start_1based=s["start_1based"],
                    genomic_end_1based=s["end_1based"],
                    strand=projection["strand"],
                    transcript_start0=s["transcript_start0"],
                    transcript_end0=s["transcript_end0"],
                    segment_length_nt=s["transcript_end0"] - s["transcript_start0"],
                    coordinate_convention="genome_1based_closed;transcript_0based_half_open",
                )
            )
    return row, provenance


def build_s2_tables(projections, biology):
    contexts = []
    exclusions = []
    segments = []
    orf_audit = []
    template_ids = {
        json.loads(p["projection_context"])["reference_template_transcript_id"]
        for p in projections
        if json.loads(p["projection_context"])["orf_model_status"]
        not in {ANNOTATED_UTR_MODE, ANNOTATED_CDS_MODE}
    }
    template_ids.update(
        p["transcript_id"]
        for p in projections
        if json.loads(p["projection_context"])["orf_model_status"] == ANNOTATED_CDS_MODE
    )
    reference_proteins = (
        biology.load_reference_proteins(biology.PROTEIN_FASTA_PATH, template_ids)
        if template_ids
        else {}
    )
    for projection in projections:
        assert projection["projection_model"] == PROJECTION_MODEL
        context = json.loads(projection["projection_context"])
        model = context["spliced_orf_model"]
        tid = projection["transcript_id"]
        assert (
            model["transcript_id"] == tid
            and context["actual_RI_full_transcript_sequence_verified"] is True
        )
        own = annotated_cds_translation(projection, biology)
        audit = dict(
            source_id="RI",
            event_id=projection["event_id"],
            transcript_id=tid,
            reconstruction_id=projection["reconstruction_id"],
            reference_template_transcript_id=context["reference_template_transcript_id"],
            ri_orf_model_status=context["orf_model_status"],
            ri_retention_coding_status="pending",
            ri_annotated_cds_translation_status="verified" if own else "not_annotated",
            ri_orf_audit_detail="",
        )
        if context["orf_model_status"] == ANNOTATED_UTR_MODE:
            assert own is not None
            start = context["ri_entry_transcript_offset0"]
            end = context["ri_exit_transcript_offset0"]
            stop = own["stop_codon_end0"]
            if stop is not None and start >= stop:
                reason = "retained_intron_in_3prime_UTR_of_actual_isoform"
            elif end <= own["annotated_cds_start0"]:
                reason = "retained_intron_in_5prime_UTR_of_actual_isoform"
            else:
                raise ValueError(
                    "RI CDS non-overlap mode contradicts actual translated coordinates"
                )
            detail = json.dumps(
                dict(
                    annotated_cds_start0=own["annotated_cds_start0"],
                    stop_codon_end0=stop,
                    ri_entry_transcript_offset0=start,
                    ri_exit_transcript_offset0=end,
                    annotated_protein_length=len(own["protein"]),
                ),
                sort_keys=True,
            )
            exclusions.append(
                dict(
                    source_id="RI",
                    event_id=projection["event_id"],
                    transcript_id=tid,
                    reconstruction_id=projection["reconstruction_id"],
                    neo_sj_gene_lineage_id=projection["neo_sj_gene_lineage_id"],
                    projection_model=PROJECTION_MODEL,
                    failed_step="RI_actual_isoform_CDS",
                    qc_reason=reason,
                    exclusion_detail=detail,
                )
            )
            audit.update(ri_retention_coding_status=reason, ri_orf_audit_detail=detail)
            orf_audit.append(audit)
            continue
        if context["orf_model_status"] == ANNOTATED_CDS_MODE:
            assert own is not None and own["protein"] == reference_proteins[tid]
            row, provenance = direct_annotated_context(projection, own, biology)
            contexts.append(row)
            segments.extend(provenance)
            audit.update(
                ri_retention_coding_status=row["event_region_status"],
                ri_orf_audit_detail="Own annotated CDS exactly reproduces versioned GENCODE protein; RI codons mapped explicitly; paired WT ORF unavailable.",
            )
            orf_audit.append(audit)
            continue
        template = context["reference_template_transcript_id"]
        if template not in reference_proteins:
            raise ValueError("Exact versioned coding template protein missing: " + template)
        built = biology.build_s2_tables(
            [projection], models={tid: model}, proteins={tid: reference_proteins[template]}
        )
        if built["contexts"]:
            row = built["contexts"][0]
            if own is not None and row["altered_coding_sequence"] != own["coding_nt"]:
                raise ValueError("Projected translation overrides the retained ENST annotated CDS")
            row["projection_assumption"] = context["orf_model_status"]
            if own is None:
                row["translation_evidence_tier"] = "predicted_ORF_from_identical_CDS_path"
            audit.update(
                ri_retention_coding_status=row["event_region_status"],
                ri_orf_audit_detail="Complete annotated RI RNA equals reconstructed MUT; counterfactual WT matches exact registered template protein.",
            )
        else:
            audit.update(
                ri_retention_coding_status="ORF_construction_failed",
                ri_orf_audit_detail=built["exclusions"][0]["qc_reason"],
            )
        contexts.extend(built["contexts"])
        exclusions.extend(built["exclusions"])
        segments.extend(built["segments"])
        orf_audit.append(audit)
    assert len(contexts) + len(exclusions) == len(projections)
    assert len(orf_audit) == len(projections)
    biology.validate_unique(contexts, ("reconstruction_id",), "annotated RI context")
    qc = [
        biology.qc_row(
            "S2",
            "actual_RI_ORF_partition",
            True,
            len(projections),
            "Every annotated RI projection has a validated context or explicit sequence exclusion.",
        ),
        biology.qc_row(
            "S2",
            "actual_RI_CDS_precedence",
            True,
            sum(a["ri_annotated_cds_translation_status"] == "verified" for a in orf_audit),
            "Own annotated CDS takes precedence over coding-template inference.",
        ),
        biology.qc_row(
            "S2",
            "full_RNA_and_registered_protein_parity",
            True,
            len(contexts),
            "Actual RI RNA is exact; own annotated CDS or the explicitly projected WT reproduces its registered protein.",
        ),
    ]
    return dict(
        contexts=contexts, exclusions=exclusions, segments=segments, qc=qc, orf_audit=orf_audit
    )
