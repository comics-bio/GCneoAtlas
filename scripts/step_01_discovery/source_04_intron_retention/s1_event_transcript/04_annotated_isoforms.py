# Biological logic | Retained introns | S1 Event and transcript interpretation
# Recover the flanking exons and retained interval, identify exact annotated RI transcripts and
# test expression and GTEx background on those ENSTs.
# Use their own CDS when applicable.
# A spliced coding template must preserve the complete coding path, even if terminal UTRs differ.

"""Exact annotated RI isoform admission and constrained coding-template mapping."""

from pathlib import Path
from importlib import import_module
import copy
import json
import re
import gffutils
import numpy as np
import pandas as pd

# =============================================================================
# Parameters: approved 2026-09-23; actual retained ENST is the expression entity.
# =============================================================================
from scripts.step_01_discovery.source_04_intron_retention.isoform_rules import PARAMETERS

MIN_TUMOR_MEDIAN_TPM = float(PARAMETERS["positive_patient_Tumor_median_TPM_exclusive"])
REQUIRED_GENE_TYPE = PARAMETERS["required_gene_type"]
GTEX_ROOT = Path("/opt/gcneo/data/GTEx")
TRANSCRIPT_SELECTION = "exact_annotated_RI_isoform_positive_patient_Tumor_gt1_GTEx_I_IV"
PROJECTION_MODEL = "annotated_RI_isoform_with_explicit_CDS_provenance"
GTEX_RULE = "GTEx_V11_GENCODE_v47_tier_contract_v2.0"
ADMISSION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "gene_id",
    "gene_symbol",
    "gene_type",
    "transcript_type",
    "genomic_start_1based",
    "genomic_end_1based",
    "max_study_transcript_median_tpm",
    "n_transcript_expression_studies",
    "ri_n_positive_patients",
    "ri_positive_patient_median_tpm",
    "ri_expression_population",
    "transcript_expression_pass",
    "gtex_transcript_id",
    "gtex_join_status",
    "gtex_safety_class",
    "gtex_safety_membership",
    "ri_isoform_admission_pass",
    "ri_isoform_admission_reason",
)
STUDY_COLUMNS = (
    "source_id",
    "transcript_id",
    "gene_id",
    "cohort_id",
    "transcript_median_tpm",
    "n_evaluable",
)
ANNOTATED_UTR_MODE = "annotated_RI_CDS_does_not_overlap_retained_intron"
ANNOTATED_CDS_MODE = "direct_annotated_RI_CDS_without_required_spliced_ORF"


def load_models(gtf_path, gene_ids):
    """Read only relevant GTF features, parsed with gffutils."""
    pattern = re.compile('gene_id "(?:' + "|".join(re.escape(g) for g in sorted(gene_ids)) + ')";')
    models = {}
    with Path(gtf_path).open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not pattern.search(line):
                continue
            feature = gffutils.feature.feature_from_line(line.rstrip("\n"))
            if feature.featuretype not in {
                "transcript",
                "exon",
                "CDS",
                "start_codon",
                "stop_codon",
            }:
                continue
            a = feature.attributes
            tid = a["transcript_id"][0]
            model = models.setdefault(
                tid,
                dict(
                    transcript_id=tid,
                    gene_id=a["gene_id"][0],
                    gene_symbol=a.get("gene_name", [""])[0],
                    gene_type=a["gene_type"][0],
                    transcript_type=a["transcript_type"][0],
                    chromosome=feature.chrom,
                    strand=feature.strand,
                    exons=[],
                    cds=[],
                    start_codons=[],
                    stop_codons=[],
                ),
            )
            if feature.featuretype == "transcript":
                continue
            key = {
                "exon": "exons",
                "CDS": "cds",
                "start_codon": "start_codons",
                "stop_codon": "stop_codons",
            }[feature.featuretype]
            model[key].append(
                dict(
                    start=feature.start,
                    end=feature.end,
                    phase=feature.frame,
                    feature=feature.featuretype,
                    feature_number=a.get("exon_number", [""])[0],
                )
            )
    for model in models.values():
        for key in ["exons", "cds", "start_codons", "stop_codons"]:
            model[key].sort(key=lambda s: (s["start"], s["end"]), reverse=model["strand"] == "-")
        assert model["exons"] and model["strand"] in {"+", "-"}
        if model["cds"]:
            model["first_cds_phase"] = int(model["cds"][0]["phase"])
    return models


def splice_out_intron(model, start, end):
    """Create an exact counterfactual splice while keeping all other RI exons."""
    result = copy.deepcopy(model)
    exons = []
    hits = 0
    for exon in model["exons"]:
        if exon["start"] < start and exon["end"] > end:
            hits += 1
            exons.extend([{**exon, "end": start - 1}, {**exon, "start": end + 1}])
        else:
            exons.append(dict(exon))
    if hits != 1:
        raise ValueError("RI must lie inside exactly one continuous annotated exon")
    result["exons"] = sorted(
        exons, key=lambda s: (s["start"], s["end"]), reverse=model["strand"] == "-"
    )
    return result


def coding_path_compatible(spliced, template):
    """Require identical complete CDS genomic path; terminal UTR differences allowed."""
    if (spliced["gene_id"], spliced["chromosome"], spliced["strand"]) != (
        template["gene_id"],
        template["chromosome"],
        template["strand"],
    ):
        return False
    if (
        not template["cds"]
        or template.get("first_cds_phase") != 0
        or not template.get("start_codons")
        or not template.get("stop_codons")
    ):
        return False
    lo = min(s["start"] for s in template["cds"])
    hi = max(s["end"] for s in template["cds"])
    observed = [
        (max(s["start"], lo), min(s["end"], hi))
        for s in spliced["exons"]
        if s["end"] >= lo and s["start"] <= hi
    ]
    expected = [(s["start"], s["end"]) for s in template["cds"]]
    stop_present = all(
        any(e["start"] <= s["start"] and e["end"] >= s["end"] for e in spliced["exons"])
        for s in template["stop_codons"]
    )
    return observed == expected and stop_present


def recover_event_contexts(events, s0_root, rmats_root):
    sources = pd.read_csv(
        s0_root / "01_ri_source_record.tsv", sep="\t", dtype={"study": str, "rmats_event_id": str}
    )
    sources = sources.loc[sources.event_id.isin(events.event_id)].copy()
    raw_columns = [
        "ID",
        "GeneID",
        "chr",
        "strand",
        "upstreamES",
        "upstreamEE",
        "downstreamES",
        "downstreamEE",
    ]
    joined = []
    paths = {}
    for study, group in sources.groupby("study", sort=True):
        path = rmats_root / ("COmics" if study.lower() == "comics" else study) / "RI.MATS.JC.txt"
        paths["rmats_" + study] = path
        raw = pd.read_csv(path, sep="\t", usecols=raw_columns, dtype={"ID": str})
        assert raw.ID.is_unique
        raw = raw.rename(
            columns={
                "ID": "rmats_event_id",
                "GeneID": "raw_gene_id",
                "chr": "raw_chromosome",
                "strand": "raw_strand",
            }
        )
        rows = group.merge(raw, on="rmats_event_id", how="left", validate="one_to_one")
        assert rows.gene_id.eq(rows.raw_gene_id).all()
        assert (
            rows.chromosome.eq(rows.raw_chromosome).all() and rows.strand.eq(rows.raw_strand).all()
        )
        assert (
            rows.intron_start_1based.eq(rows.upstreamEE + 1).all()
            and rows.intron_end_1based.eq(rows.downstreamES).all()
        )
        joined.append(
            rows[["event_id", "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"]]
        )
    contexts = pd.concat(joined, ignore_index=True).drop_duplicates()
    assert contexts.event_id.is_unique and set(contexts.event_id) == set(events.event_id)
    contexts["genomic_start_1based"] = contexts.upstreamES + 1
    contexts["genomic_end_1based"] = contexts.downstreamEE
    return contexts, paths


def build_s1_tables(membership_rows, *, project_root, s0_root, biology):
    import pysam
    from scripts.step_01_discovery.shared.transcript_expression import load_transcript_expression

    safety = import_module("05_gtex_safety")
    positive_expression = import_module("06_positive_expression")
    assert PARAMETERS["Tumor_expression_population"] == positive_expression.EXPRESSION_POPULATION
    assert set(PARAMETERS["GTEx_allowed_classes"].split(";")) == set(safety.ALLOWED_PRIMARY_TIERS)
    membership = pd.DataFrame(membership_rows)
    events = membership.loc[membership.retained_for_ri_s1.map(biology.truthy)].copy()
    assert events.event_id.is_unique
    contexts, inputs = recover_event_contexts(events, s0_root, biology.RMATS_SOURCE_ROOT)
    models = load_models(biology.GTF_PATH, set(events.gene_id))
    events = events.merge(contexts, on="event_id", validate="one_to_one")
    exon_lookup = {}
    for model in models.values():
        for exon in model["exons"]:
            key = (
                model["gene_id"],
                model["chromosome"],
                model["strand"],
                exon["start"],
                exon["end"],
            )
            exon_lookup.setdefault(key, []).append(model["transcript_id"])
    matches = []
    no_exact = []
    for event in events.to_dict("records"):
        key = (
            event["gene_id"],
            event["chromosome"],
            event["strand"],
            int(event["genomic_start_1based"]),
            int(event["genomic_end_1based"]),
        )
        tids = exon_lookup.get(key, [])
        if not tids:
            no_exact.append(event)
        for tid in tids:
            model = models[tid]
            matches.append(
                dict(
                    source_id="RI",
                    event_id=event["event_id"],
                    transcript_id=tid,
                    gene_id=model["gene_id"],
                    gene_symbol=event["gene_symbol"],
                    gene_type=model["gene_type"],
                    transcript_type=model["transcript_type"],
                    genomic_start_1based=key[3],
                    genomic_end_1based=key[4],
                )
            )
    admission = pd.DataFrame(matches)
    assert not admission.duplicated(["event_id", "transcript_id"]).any()
    expression, sizes, expression_inputs = load_transcript_expression(
        project_root,
        paired_table=biology.FORMAL_PAIR_MANIFEST,
        ri_transcripts=set(admission.transcript_id),
    )
    inputs.update(expression_inputs)
    median_columns = ["median_TPM_" + str(s) for s in sizes.index]
    admission = admission.merge(
        expression[["transcript_id", "gene_id", *median_columns]],
        on=["transcript_id", "gene_id"],
        how="left",
        validate="many_to_one",
    )
    values = admission[median_columns].to_numpy(float)
    assert np.isfinite(values).all() and (values >= 0).all()
    admission["max_study_transcript_median_tpm"] = values.max(axis=1)
    admission["n_transcript_expression_studies"] = len(sizes)
    positive, patient_expression, positive_inputs = (
        positive_expression.load_event_positive_expression(s0_root, events, admission, expression)
    )
    inputs.update(positive_inputs)
    admission = admission.merge(
        positive, on=["source_id", "event_id", "transcript_id", "gene_id"], validate="one_to_one"
    )
    admission["transcript_expression_pass"] = admission.ri_positive_patient_median_tpm.gt(
        MIN_TUMOR_MEDIAN_TPM
    )
    gtex_path = GTEX_ROOT / "GTEx_V11_All_Tissues_median_wide_form.csv"
    from scripts.step_01_discovery.shared.tissues import require_gtex_panel, tissue_rows

    vocabulary = pd.DataFrame(tissue_rows()).set_index("gtex_tissue_detail")
    gtex = pd.read_csv(gtex_path).set_index("transcript_id")
    require_gtex_panel(gtex.columns)
    if not gtex.index.is_unique:
        raise ValueError("Duplicate GTEx transcript ID")
    gtex_rows = []
    for tid in admission.transcript_id.unique():
        if tid not in gtex.index:
            gtex_rows.append(
                dict(
                    transcript_id=tid,
                    gtex_transcript_id="not_available",
                    gtex_join_status="unmatched_exact_version",
                    gtex_safety_class="safety_unknown",
                    gtex_safety_membership=False,
                )
            )
            continue
        records = []
        for tissue, tpm in gtex.loc[tid].items():
            vocab = vocabulary.loc[tissue]
            assert np.isfinite(tpm) and tpm >= 0 and vocab.mapping_status == "approved"
            records.append(
                dict(
                    median_tpm=float(tpm),
                    data_complete=True,
                    normalized_group=vocab.normalized_group,
                    is_vital_group=vocab.is_vital_group == "true",
                    is_testis=vocab.is_testis == "true",
                    is_stomach=vocab.is_stomach == "true",
                    mapping_status="approved",
                )
            )
        cls = safety.classify_safety(records, "matched_exact_version")
        gtex_rows.append(
            dict(
                transcript_id=tid,
                gtex_transcript_id=tid,
                gtex_join_status="matched_exact_version",
                gtex_safety_class=cls,
                gtex_safety_membership=cls in safety.ALLOWED_PRIMARY_TIERS,
            )
        )
    admission = admission.merge(pd.DataFrame(gtex_rows), on="transcript_id", validate="many_to_one")
    admission["ri_isoform_admission_pass"] = (
        admission.transcript_expression_pass
        & admission.gene_type.eq(REQUIRED_GENE_TYPE)
        & admission.gtex_safety_membership
    )
    admission["ri_isoform_admission_reason"] = np.select(
        [
            ~admission.transcript_expression_pass,
            ~admission.gene_type.eq(REQUIRED_GENE_TYPE),
            admission.gtex_safety_class.eq("safety_unknown"),
            ~admission.gtex_safety_membership,
        ],
        [
            "RI_isoform_positive_patient_Tumor_median_not_gt1",
            "gene_not_protein_coding",
            "GTEx_not_evaluable",
            "GTEx_not_Class_I_IV",
        ],
        default="admitted",
    )
    unique_tx = admission[["transcript_id", "gene_id"] + median_columns].drop_duplicates()
    assert unique_tx.transcript_id.is_unique
    study_table = unique_tx.melt(
        id_vars=["transcript_id", "gene_id"],
        value_vars=median_columns,
        var_name="cohort_id",
        value_name="transcript_median_tpm",
    )
    study_table["source_id"] = "RI"
    study_table["cohort_id"] = study_table.cohort_id.str.removeprefix("median_TPM_")
    study_table["n_evaluable"] = study_table.cohort_id.map(sizes)
    inputs.update(
        s0_source_records=s0_root / "01_ri_source_record.tsv",
        gencode_gtf=biology.GTF_PATH,
        genome_fasta=biology.GENOME_FASTA_PATH,
        gtex_median=gtex_path,
    )
    master = []
    projections = []
    audit = []
    segments = []
    event_index = events.set_index("event_id").to_dict("index")
    for row in admission.loc[~admission.ri_isoform_admission_pass].to_dict("records"):
        audit.append(
            dict(
                source_id="RI",
                event_id=row["event_id"],
                transcript_id_source="GENCODE_v49_annotated_RI",
                transcript_id=row["transcript_id"],
                transcript_selection=TRANSCRIPT_SELECTION,
                neo_sj_id=biology.stable_id("RIJ", row["event_id"]),
                neo_sj_gene_lineage_id=biology.stable_id("RILIN", row["event_id"]),
                reconstruction_id="",
                failed_step="RI_isoform_admission",
                qc_reason=row["ri_isoform_admission_reason"],
                exclusion_detail="Expression and GTEx are evaluated on this retained isoform ENST.",
                source_record_count=event_index[row["event_id"]]["n_studies_observed"],
            )
        )
    fasta = pysam.FastaFile(str(biology.GENOME_FASTA_PATH))
    try:
        for row in admission.loc[admission.ri_isoform_admission_pass].to_dict("records"):
            event = {**event_index[row["event_id"]], "event_id": row["event_id"]}
            ri = models[row["transcript_id"]]
            start, end = int(event["intron_start_1based"]), int(event["intron_end_1based"])
            spliced = splice_out_intron(ri, start, end)
            own_cds_outside = bool(ri["cds"]) and not any(
                s["start"] <= end and s["end"] >= start for s in ri["cds"]
            )
            if own_cds_outside:
                candidates = [ri]
            else:
                candidates = [
                    m
                    for m in models.values()
                    if m["gene_type"] == "protein_coding"
                    and m["transcript_type"] == "protein_coding"
                    and coding_path_compatible(spliced, m)
                ]
                if ri["cds"]:
                    own_start = biology.cds_coordinates(ri)[0]
                    candidates = [
                        m for m in candidates if biology.cds_coordinates(m)[0] == own_start
                    ]
                    if not candidates:
                        candidates = [ri]
            if not candidates:
                audit.append(
                    dict(
                        source_id="RI",
                        event_id=event["event_id"],
                        transcript_id_source="GENCODE_v49_annotated_RI",
                        transcript_id=ri["transcript_id"],
                        transcript_selection=TRANSCRIPT_SELECTION,
                        neo_sj_id=biology.stable_id("RIJ", event["event_id"]),
                        neo_sj_gene_lineage_id=biology.stable_id("RILIN", event["event_id"]),
                        reconstruction_id="",
                        failed_step="RI_ORF_projection",
                        qc_reason="no_exact_compatible_coding_path",
                        exclusion_detail="No complete matching CDS/start/stop path; no arbitrary ORF translation.",
                        source_record_count=event["n_studies_observed"],
                    )
                )
            for template in sorted(candidates, key=lambda m: m["transcript_id"]):
                model = copy.deepcopy(spliced)
                for field in ["cds", "first_cds_phase", "start_codons", "stop_codons"]:
                    model[field] = copy.deepcopy(template[field])
                model["template_transcript_id"] = template["transcript_id"]
                mode = (
                    ANNOTATED_UTR_MODE
                    if own_cds_outside
                    else (
                        ANNOTATED_CDS_MODE
                        if ri["cds"] and template["transcript_id"] == ri["transcript_id"]
                        else (
                            "annotated_RI_CDS_with_matched_spliced_template"
                            if ri["cds"]
                            else "predicted_ORF_from_identical_spliced_CDS_path"
                        )
                    )
                )
                rid = biology.stable_id(
                    "RIREC", event["event_id"], ri["transcript_id"], template["transcript_id"], mode
                )
                wt_nt, wt_segments = biology.assemble_transcript(
                    model, biology.build_transcript_segments(model, start, end, False), fasta.fetch
                )
                mut_nt, mut_segments = biology.assemble_transcript(
                    model, biology.build_transcript_segments(model, start, end, True), fasta.fetch
                )
                observed_nt, _ = biology.assemble_transcript(ri, ri["exons"], fasta.fetch)
                assert mut_nt == observed_nt, (
                    "Projected MUT must equal the complete actual RI exon-chain RNA"
                )
                intron = next(s for s in mut_segments if s["feature"] == "retained_intron")
                context = dict(
                    ri_entry_transcript_offset0=intron["transcript_start0"],
                    ri_exit_transcript_offset0=intron["transcript_end0"],
                    model="actual_annotated_RI_isoform",
                    orf_model_status=mode,
                    spliced_orf_model=model,
                    annotated_ri_cds=ri["cds"],
                    annotated_ri_start_codons=ri["start_codons"],
                    annotated_ri_stop_codons=ri["stop_codons"],
                    reference_template_transcript_id="not_applicable"
                    if mode == ANNOTATED_CDS_MODE
                    else template["transcript_id"],
                    annotated_ri_exons=ri["exons"],
                    gtex_safety_class=row["gtex_safety_class"],
                    max_study_transcript_median_tpm=row["max_study_transcript_median_tpm"],
                    ri_positive_patient_median_tpm=row["ri_positive_patient_median_tpm"],
                    ri_n_positive_patients=row["ri_n_positive_patients"],
                    ri_expression_population=row["ri_expression_population"],
                    actual_RI_full_transcript_sequence_verified=True,
                )
                shared = dict(
                    source_id="RI",
                    event_id=event["event_id"],
                    gene_symbol=event["gene_symbol"],
                    transcript_id=ri["transcript_id"],
                    neo_sj_id=biology.stable_id("RIJ", event["event_id"]),
                    neo_sj_gene_lineage_id=biology.stable_id("RILIN", event["event_id"]),
                    reconstruction_id=rid,
                    canonical_gene_id=event["gene_id"],
                    canonical_gene_name=event["gene_symbol"],
                    chromosome=event["chromosome"],
                    intron_start_1based=start,
                    intron_end_1based=end,
                    strand=event["strand"],
                    kwok_topology="retained_intron",
                    **biology._frequency_fields(event),
                )
                shared["any_parent_tissue_not_evaluable"] = False
                shared["target_organ_background_flag"] = bool(
                    gtex.loc[ri["transcript_id"], "Stomach"] > safety.EXPRESSED_TPM_THRESHOLD
                )
                shared["immune_privileged_expression_flag"] = bool(
                    gtex.loc[ri["transcript_id"], "Testis"] > safety.EXPRESSED_TPM_THRESHOLD
                )
                master.append(
                    {
                        **shared,
                        "transcript_selection": TRANSCRIPT_SELECTION,
                        "topology_note": mode,
                        "n_skipped_exons": 0,
                        "academic_event_label": event["event_id"],
                        "source_record_count": event["n_studies_observed"],
                    }
                )
                projections.append(
                    {
                        **shared,
                        "projection_status": "pass",
                        "projection_model": PROJECTION_MODEL,
                        "projection_context": json.dumps(
                            context, separators=(",", ":"), sort_keys=True
                        ),
                        "junction_evidence": "paired_rmats_RI_two_boundaries_and_intron_body",
                        "reference_model_evidence": "GENCODE_v49_actual_RI_isoform;CDS_source="
                        + template["transcript_id"],
                        "projection_assumption": mode,
                        "full_length_observed": False,
                        "projection_evidence_tier": "annotated_RNA_structure_ORF_model_not_observed_translation",
                        "wt_transcript_nt": wt_nt,
                        "mut_transcript_nt": mut_nt,
                        "mut_junction_offset0": intron["transcript_start0"],
                        "wt_segment_trace": biology._segment_trace(wt_segments),
                        "mut_segment_trace": biology._segment_trace(mut_segments),
                    }
                )
                for role, rows in [("WT_reference", wt_segments), ("MUT_candidate", mut_segments)]:
                    for segment in rows:
                        segments.append(
                            dict(
                                source_id="RI",
                                event_id=event["event_id"],
                                neo_sj_id=shared["neo_sj_id"],
                                neo_sj_gene_lineage_id=shared["neo_sj_gene_lineage_id"],
                                segment_provenance_id=biology.stable_id(
                                    "RISEG", rid, role, segment["segment_index_1based"]
                                ),
                                reconstruction_id=rid,
                                transcript_id=ri["transcript_id"],
                                sequence_role=role,
                                segment_index_1based=segment["segment_index_1based"],
                                segment_feature=segment["feature"],
                                source_feature_type=segment["feature"],
                                source_feature_id=segment.get("feature_number", ""),
                                genomic_start_1based=segment["start"],
                                genomic_end_1based=segment["end"],
                                strand=event["strand"],
                                transcript_start0=segment["transcript_start0"],
                                transcript_end0=segment["transcript_end0"],
                                segment_length_nt=segment["segment_length_nt"],
                                junction_role="retained_intron_segment"
                                if segment["feature"] == "retained_intron"
                                else "reference_exon",
                                coordinate_convention="genome_1based_closed;transcript_0based_half_open",
                                segment_nt_sha256="not_computed",
                            )
                        )
    finally:
        fasta.close()
    for event in no_exact:
        audit.append(
            dict(
                source_id="RI",
                event_id=event["event_id"],
                transcript_id_source="GENCODE_v49_annotated_RI",
                transcript_id="",
                transcript_selection=TRANSCRIPT_SELECTION,
                neo_sj_id=biology.stable_id("RIJ", event["event_id"]),
                neo_sj_gene_lineage_id=biology.stable_id("RILIN", event["event_id"]),
                reconstruction_id="",
                failed_step="RI_isoform_mapping",
                qc_reason="no_exact_annotated_RI_exon",
                exclusion_detail="No exact exon1-intron-exon2 outer-boundary match.",
                source_record_count=event["n_studies_observed"],
            )
        )
    biology.validate_unique(master, ("reconstruction_id",), "S1 master")
    biology.validate_unique(projections, ("reconstruction_id",), "S1 projection")
    assert set(events.event_id) == {r["event_id"] for r in master} | {r["event_id"] for r in audit}
    projected = {(r["event_id"], r["transcript_id"]) for r in master}
    failed = {(r["event_id"], r["transcript_id"]) for r in audit}
    assert projected.isdisjoint(failed)
    assert projected | failed == set(
        map(tuple, admission[["event_id", "transcript_id"]].to_numpy())
    ) | {(e["event_id"], "") for e in no_exact}
    qc = [
        biology.qc_row(
            "S1",
            "exact_RI_isoform_partition",
            True,
            len(admission),
            "Every exact event-ENST mapping is projected or explicitly excluded.",
        ),
        biology.qc_row(
            "S1",
            "RI_positive_patient_Tumor_gt1_and_GTEx_I_IV",
            True,
            int(admission.ri_isoform_admission_pass.sum()),
            "GTEx and strict pooled event-positive-patient median >1 apply to the same actual RI ENST; zeros retained.",
        ),
        biology.qc_row(
            "S1",
            "full_annotated_RI_RNA_parity",
            True,
            len(projections),
            "MUT RNA exactly equals the annotated full RI exon-chain sequence.",
        ),
    ]
    return dict(
        master=master,
        projection=projections,
        audit=audit,
        segments=segments,
        qc=qc,
        isoform_admission=admission[list(ADMISSION_COLUMNS)].to_dict("records"),
        isoform_study_expression=study_table[list(STUDY_COLUMNS)].to_dict("records"),
        positive_patient_expression=patient_expression.to_dict("records"),
        input_paths=inputs,
    )
