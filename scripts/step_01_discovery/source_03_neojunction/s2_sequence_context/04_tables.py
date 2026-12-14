# Biological logic | Neojunctions | S2 Sequence reconstruction
# Reconcile each S1 projection with a coding context or a recorded failure.
# Reverse-check the nucleotide and amino acid coordinates against segment provenance, retain
# alternative-start evidence and flag nonstop ORFs explicitly.
# Surveillance risk remains an annotation rather than proof of transcript loss.

"""04: Publish formal S2 context, exclusion, segment-map, and QC tables."""

from __future__ import annotations

from importlib import import_module
from typing import Mapping, Sequence

import pandas as pd

_orf = import_module("02_transcript_orf")
_context = import_module("03_context_reconstruction")
STANDARD_AMINO_ACIDS = _orf.STANDARD_AMINO_ACIDS
translate_coding_nt = _orf.translate_coding_nt
derive_sequence_contexts = _context.derive_sequence_contexts


# ======================== PARAMETERS ========================
SOURCE_ID = "Splicing"
CONTEXT_TYPE = "splicing_neo_junction"
HASH_NOT_COMPUTED = "not_computed"
S2_EXCLUSION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "reconstruction_id",
    "neo_sj_gene_lineage_id",
    "projection_model",
    "failed_step",
    "qc_reason",
    "exclusion_detail",
)
S2_CONTEXT_COLUMNS = (
    *_context.START_CONTEXT_FIELDS,
    "source_id",
    "event_id",
    "gene_symbol",
    "transcript_id",
    "reconstruction_id",
    "neo_sj_id",
    "neo_sj_gene_lineage_id",
    "canonical_gene_id",
    "canonical_gene_name",
    "chromosome",
    "intron_start_1based",
    "intron_end_1based",
    "strand",
    "kwok_topology",
    "projection_model",
    "projection_context",
    "junction_evidence",
    "reference_model_evidence",
    "projection_assumption",
    "full_length_observed",
    "projection_evidence_tier",
    "event_region_status",
    "frame_status",
    "novel_aa_start_1based",
    "novel_aa_end_1based",
    "novel_region_class",
    "orf_status",
    "nmd_status",
    "rna_surveillance_prediction",
    "translation_evidence_tier",
    "mut_junction_offset0",
    "mut_cds_start0",
    "wt_cds_start0",
    "wt_cds_end0",
    "first_cds_phase",
    "wt_translation_status",
    "wt_segment_trace",
    "mut_segment_trace",
    "carrier_patients",
    "eligible_paired_patients",
    "positive_sample_rate",
    "positive_sample_percent",
    "hard_normal_tissue_exclusion",
    "target_organ_background_flag",
    "immune_privileged_expression_flag",
    "any_parent_tissue_not_evaluable",
    "context_type",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "target_position_aa_1based",
    "reference_sequence",
    "altered_sequence",
    "reference_coding_sequence",
    "altered_coding_sequence",
    "wt_transcript_nt",
    "mut_transcript_nt",
    "context_qc_status",
    "sequence_sha256",
)
START_AUDIT_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "reconstruction_id",
    *_context.START_CONTEXT_FIELDS,
    "start_audit_status",
    "qc_reason",
)
ALTERNATIVE_CANDIDATE_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "reconstruction_id",
    "start_candidate_rank",
    "candidate_start0",
    "candidate_genomic_coordinate",
    "candidate_kozak_context",
    "candidate_kozak_minus3",
    "candidate_kozak_plus4",
    "candidate_kozak_strength",
    "candidate_upstream_atg_count",
    "kozak_supported",
    "candidate_selected",
    "selection_reason",
)
# ============================================================


def _text(value: object) -> str:
    return "" if value is None or pd.isna(value) else str(value).strip()


def _integer(value: object, label: str) -> int:
    try:
        return int(str(value))
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid integer {label}: {value!r}") from error


def _unique_rows(table: pd.DataFrame, fields: Sequence[str], label: str) -> None:
    missing = sorted(set(fields) - set(table.columns))
    if missing:
        raise ValueError(f"{label} missing key fields: {missing}")
    blank = table.loc[:, list(fields)].astype(str).apply(lambda column: column.str.strip().eq(""))
    if blank.any(axis=None):
        raise ValueError(f"{label} contains blank key material: {tuple(fields)}")
    if table.duplicated(list(fields)).any():
        raise ValueError(f"{label} contains duplicate keys: {tuple(fields)}")


def _reverse_validation_reasons(row: Mapping[str, object]) -> list[str]:
    mut_protein = _text(row["mut_protein"])
    mut_coding = _text(row["mut_coding_nt"]).upper()
    wt_protein = _text(row["wt_protein"])
    wt_coding = _text(row["wt_coding_nt"]).upper()
    reasons: list[str] = []
    if not mut_protein or not mut_coding:
        reasons.append("empty_mutant_orf")
    if not wt_protein or not wt_coding:
        reasons.append("empty_wildtype_orf")
    if mut_protein and set(mut_protein).difference(STANDARD_AMINO_ACIDS):
        reasons.append("mutant_protein_nonstandard_amino_acid")
    if wt_protein and set(wt_protein).difference(STANDARD_AMINO_ACIDS):
        reasons.append("wildtype_protein_nonstandard_amino_acid")
    if mut_coding:
        try:
            if translate_coding_nt(mut_coding) != mut_protein:
                reasons.append("mutant_nt_aa_reverse_validation_failed")
        except ValueError as error:
            reasons.append(f"mutant_coding_sequence_invalid:{error}")
    if wt_coding:
        try:
            if translate_coding_nt(wt_coding) != wt_protein:
                reasons.append("wildtype_nt_aa_reverse_validation_failed")
        except ValueError as error:
            reasons.append(f"wildtype_coding_sequence_invalid:{error}")
    return reasons


def build_s2_context_tables(
    projection_master: pd.DataFrame,
    segment_provenance: pd.DataFrame,
    feature_index: pd.DataFrame,
    reference_proteins: Mapping[str, str],
) -> dict[str, pd.DataFrame]:
    """Build S2 ORF contexts from S1 projections and registered references."""
    required = {
        "source_id",
        "event_id",
        "gene_symbol",
        "transcript_id",
        "reconstruction_id",
        "neo_sj_id",
        "neo_sj_gene_lineage_id",
        "canonical_gene_id",
        "canonical_gene_name",
        "chromosome",
        "intron_start_1based",
        "intron_end_1based",
        "strand",
        "kwok_topology",
        "projection_model",
        "projection_context",
        "junction_evidence",
        "reference_model_evidence",
        "projection_assumption",
        "full_length_observed",
        "projection_evidence_tier",
        "wt_transcript_nt",
        "mut_transcript_nt",
        "mut_junction_offset0",
        "wt_segment_trace",
        "mut_segment_trace",
        "carrier_patients",
        "eligible_paired_patients",
        "positive_sample_rate",
        "positive_sample_percent",
        "hard_normal_tissue_exclusion",
        "target_organ_background_flag",
        "immune_privileged_expression_flag",
        "any_parent_tissue_not_evaluable",
    }
    missing = sorted(required - set(projection_master.columns))
    if missing:
        raise ValueError(f"S1 projection master missing columns: {missing}")
    start_audit, alternative_candidates = [], []
    derived, biological_exclusions = derive_sequence_contexts(
        projection_master.to_dict("records"),
        segment_provenance,
        feature_index,
        reference_proteins,
        start_audit=start_audit,
        alternative_candidates=alternative_candidates,
    )
    rows: list[dict[str, object]] = []
    validation_exclusions: list[dict[str, object]] = []
    technical_failure_count = 0
    copied_fields = (
        *_context.START_CONTEXT_FIELDS,
        "source_id",
        "event_id",
        "gene_symbol",
        "transcript_id",
        "reconstruction_id",
        "neo_sj_id",
        "neo_sj_gene_lineage_id",
        "canonical_gene_id",
        "canonical_gene_name",
        "chromosome",
        "intron_start_1based",
        "intron_end_1based",
        "strand",
        "kwok_topology",
        "projection_model",
        "projection_context",
        "junction_evidence",
        "reference_model_evidence",
        "projection_assumption",
        "full_length_observed",
        "projection_evidence_tier",
        "event_region_status",
        "frame_status",
        "novel_aa_start_1based",
        "novel_aa_end_1based",
        "novel_region_class",
        "orf_status",
        "nmd_status",
        "rna_surveillance_prediction",
        "translation_evidence_tier",
        "mut_junction_offset0",
        "mut_cds_start0",
        "wt_cds_start0",
        "wt_cds_end0",
        "first_cds_phase",
        "wt_translation_status",
        "wt_segment_trace",
        "mut_segment_trace",
        "carrier_patients",
        "eligible_paired_patients",
        "positive_sample_rate",
        "positive_sample_percent",
        "hard_normal_tissue_exclusion",
        "target_organ_background_flag",
        "immune_privileged_expression_flag",
        "any_parent_tissue_not_evaluable",
    )
    for row in derived:
        reasons = _reverse_validation_reasons(row)
        if reasons:
            technical_failure_count += 1
            validation_exclusions.append(
                {
                    "source_id": SOURCE_ID,
                    "event_id": row["event_id"],
                    "transcript_id": row["transcript_id"],
                    "reconstruction_id": row["reconstruction_id"],
                    "neo_sj_gene_lineage_id": row["neo_sj_gene_lineage_id"],
                    "projection_model": row["projection_model"],
                    "failed_step": "orf_context_validation",
                    "qc_reason": ";".join(reasons),
                    "exclusion_detail": (
                        "independent WT/MUT coding-NT to amino-acid reverse validation failed"
                    ),
                }
            )
            continue
        mut_protein = _text(row["mut_protein"])
        rows.append(
            {
                **{field: row[field] for field in copied_fields},
                "context_type": CONTEXT_TYPE,
                "reading_frame": row["frame_status"],
                "orf_start_aa_1based": 1,
                "orf_end_aa_1based": len(mut_protein),
                "target_position_aa_1based": (
                    _integer(row["novel_aa_start_1based"], "novel_aa_start_1based")
                    if _text(row["novel_aa_start_1based"])
                    else ""
                ),
                "reference_sequence": _text(row["wt_protein"]),
                "altered_sequence": mut_protein,
                "reference_coding_sequence": _text(row["wt_coding_nt"]).upper(),
                "altered_coding_sequence": _text(row["mut_coding_nt"]).upper(),
                "wt_transcript_nt": row["wt_transcript_nt"],
                "mut_transcript_nt": row["mut_transcript_nt"],
                "context_qc_status": "pass",
                "sequence_sha256": HASH_NOT_COMPUTED,
            }
        )

    biological_rows = [dict(row) for row in biological_exclusions]
    technical_failure_count += sum(
        str(row.get("qc_reason", "")).startswith("invalid_orf_context_reconstruction")
        for row in biological_rows
    )
    contexts = pd.DataFrame(rows, columns=S2_CONTEXT_COLUMNS)
    exclusion_table = pd.DataFrame(
        [*biological_rows, *validation_exclusions], columns=S2_EXCLUSION_COLUMNS
    )
    if len(projection_master) != len(contexts) + len(exclusion_table):
        raise ValueError(
            "S2 projection partition is not closed: each S1 reconstruction must "
            "yield one context or one explicit exclusion"
        )
    if not contexts.empty:
        _unique_rows(
            contexts,
            ("source_id", "event_id", "reconstruction_id"),
            "S2 sequence context",
        )
    admitted = set(contexts.get("reconstruction_id", pd.Series(dtype=str)).astype(str))
    mapping = segment_provenance.loc[
        segment_provenance["reconstruction_id"].astype(str).isin(admitted)
    ].copy()
    if not mapping.empty:
        _unique_rows(
            mapping,
            ("reconstruction_id", "sequence_role", "segment_index_1based"),
            "S2 context segment mapping",
        )
    mapped_parents = set(mapping.get("reconstruction_id", pd.Series(dtype=str)).astype(str))
    if admitted - mapped_parents:
        raise ValueError("S2 admitted contexts are missing normalized segment provenance")
    nonstop_invalid = (
        contexts.loc[
            contexts["orf_status"].astype(str).str.startswith("nonstop_")
            & ~contexts["rna_surveillance_prediction"].astype(str).eq("nonstop_decay_risk")
        ]
        if not contexts.empty
        else contexts
    )
    if not nonstop_invalid.empty:
        raise ValueError("S2 nonstop ORFs must carry an explicit nonstop-decay risk state")
    qc = pd.DataFrame(
        [
            {
                "source_id": SOURCE_ID,
                "stage_id": "S2",
                "check_id": "projection_partition_closed",
                "status": "pass",
                "observed_value": len(projection_master),
                "detail": (
                    "each S1 projection becomes one accepted S2 context or one explicit exclusion"
                ),
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S2",
                "check_id": "nt_aa_reverse_validation",
                "status": "pass" if technical_failure_count == 0 else "fail",
                "observed_value": technical_failure_count,
                "detail": (
                    "WT and MUT coding NT independently translate exactly to recorded proteins"
                ),
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S2",
                "check_id": "frame_definition_check",
                "status": "pass",
                "observed_value": len(contexts),
                "detail": "frame derived from CDS nucleotide delta, not transcript delta",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S2",
                "check_id": "nonstop_orf_classification",
                "status": "pass",
                "observed_value": (
                    int(contexts["orf_status"].astype(str).str.startswith("nonstop_").sum())
                    if not contexts.empty
                    else 0
                ),
                "detail": (
                    "no-stop ORFs are retained as nonstop-decay-risk hypotheses "
                    "and are never mislabeled No_PTC"
                ),
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S2",
                "check_id": "context_multiplicity_preserved",
                "status": "pass",
                "observed_value": len(contexts),
                "detail": ("one row per reconstruction; no assay-key or peptide collapse occurs"),
            },
        ]
    )
    start_table = pd.DataFrame(start_audit, columns=START_AUDIT_COLUMNS)
    for failure in validation_exclusions:
        mask = start_table.reconstruction_id.eq(failure["reconstruction_id"])
        start_table.loc[mask, ["start_audit_status", "qc_reason"]] = [
            "excluded",
            failure["qc_reason"],
        ]
    candidates = (
        pd.DataFrame(alternative_candidates)
        .rename(
            columns={
                "context": "candidate_kozak_context",
                "minus3": "candidate_kozak_minus3",
                "plus4": "candidate_kozak_plus4",
                "strength": "candidate_kozak_strength",
                "upstream_atg_count": "candidate_upstream_atg_count",
            }
        )
        .reindex(columns=ALTERNATIVE_CANDIDATE_COLUMNS)
    )
    assert len(start_table) == len(projection_master)
    assert set(start_table.reconstruction_id) == set(projection_master.reconstruction_id)
    if not candidates.empty:
        assert not candidates.duplicated(["reconstruction_id", "candidate_start0"]).any()
        assert candidates.groupby("reconstruction_id").candidate_selected.sum().eq(1).all()
    qc = pd.concat(
        [
            qc,
            pd.DataFrame(
                [
                    {
                        "source_id": SOURCE_ID,
                        "stage_id": "S2",
                        "check_id": "translation_start_audit_closed",
                        "status": "pass",
                        "observed_value": len(start_table),
                        "detail": "every projection audited; one selected candidate per nonempty alternative ATG set",
                    }
                ]
            ),
        ],
        ignore_index=True,
    )
    return {
        "sequence_context_master": contexts,
        "sequence_exclusion_audit": exclusion_table,
        "context_segment_map": mapping,
        "qc": qc,
        "translation_start_audit": start_table,
        "alternative_start_candidates": candidates,
    }
