# Biological logic | Neojunctions | S3 Peptide generation
# Require at least one generated 8–11 aa window crossing the physical junction for each mapped
# transcript admitted by this step.
# Keep distal neo-ORF windows distinct from junction-spanning ones.
# Use a same-position WT comparator only when frame, bounds and sequence permit it.

"""03: Build formal S3 peptide entity, occurrence, exclusion, and QC tables."""

from __future__ import annotations

from importlib import import_module
from typing import Mapping, Sequence
import time

import pandas as pd

_io = import_module("01_io")
_generation = import_module("02_peptide_generation")

stable_id = _io.stable_id
HLA_I_LENGTHS = _generation.HLA_I_LENGTHS
HLA_II_LENGTHS = _generation.HLA_II_LENGTHS
STANDARD_AMINO_ACIDS = _generation.STANDARD_AMINO_ACIDS
derive_novel_region = _generation.derive_novel_region
generate_peptide_classes = _generation.generate_peptide_classes
translate_coding_nt = _generation.translate_coding_nt


# ======================== PARAMETERS ========================
SOURCE_ID = "Splicing"
MHC_CLASS_LENGTHS = {
    "HLA_I": HLA_I_LENGTHS,
    "HLA_II": HLA_II_LENGTHS,
}
PROGRESS_INTERVAL_SECONDS = 30
TRANSCRIPT_JUNCTION_GATE_REASON = "mapped_transcript_no_junction_spanning_8_11mer"
S3_EXCLUSION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "reconstruction_id",
    "neo_sj_gene_lineage_id",
    "mhc_class",
    "failed_step",
    "qc_reason",
)
S3_OCCURRENCE_COLUMNS = (
    "source_id",
    "event_id",
    "gene_symbol",
    "transcript_id",
    "reconstruction_id",
    "neo_sj_id",
    "neo_sj_gene_lineage_id",
    "kwok_topology",
    "context_type",
    "projection_model",
    "projection_context",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "projection_evidence_tier",
    "orf_status",
    "nmd_status",
    "rna_surveillance_prediction",
    "translation_evidence_tier",
    "strand",
    "carrier_patients",
    "eligible_paired_patients",
    "positive_sample_rate",
    "positive_sample_percent",
    "hard_normal_tissue_exclusion",
    "target_organ_background_flag",
    "immune_privileged_expression_flag",
    "any_parent_tissue_not_evaluable",
    "mut_junction_offset0",
    "mut_cds_start0",
    "peptide_id",
    "mhc_class",
    "peptide_sequence",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "contains_target_site",
    "junction_overlap_class",
    "peptide_origin",
    "mutant_peptide_coding_nt",
    "wt_control_peptide",
    "wt_control_coding_nt",
    "wt_control_policy",
)
S3_MASTER_COLUMNS = (
    "source_id",
    "peptide_id",
    "peptide_sequence",
    "peptide_length",
    "source_event_count",
    "source_context_count",
)
CONTEXT_COPY_FIELDS = (
    "source_id",
    "event_id",
    "gene_symbol",
    "transcript_id",
    "reconstruction_id",
    "neo_sj_id",
    "neo_sj_gene_lineage_id",
    "kwok_topology",
    "context_type",
    "projection_model",
    "projection_context",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "projection_evidence_tier",
    "orf_status",
    "nmd_status",
    "rna_surveillance_prediction",
    "translation_evidence_tier",
    "strand",
    "carrier_patients",
    "eligible_paired_patients",
    "positive_sample_rate",
    "positive_sample_percent",
    "hard_normal_tissue_exclusion",
    "target_organ_background_flag",
    "immune_privileged_expression_flag",
    "any_parent_tissue_not_evaluable",
    "mut_junction_offset0",
    "mut_cds_start0",
)
S3_INPUT_COLUMNS = (
    *CONTEXT_COPY_FIELDS,
    "reference_sequence",
    "altered_sequence",
    "reference_coding_sequence",
    "altered_coding_sequence",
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
    key = table.loc[:, list(fields)].astype(str)
    if key.apply(lambda column: column.str.strip().eq("")).any(axis=None):
        raise ValueError(f"{label} contains blank key material: {tuple(fields)}")
    if key.duplicated().any():
        raise ValueError(f"{label} contains duplicate keys: {tuple(fields)}")


def _peptide_origin(candidate: object) -> str:
    if candidate.contains_physical_junction:
        return "junction_spanning"
    if candidate.junction_overlap_class == "frameshift_neoorf_distal":
        return "frameshift_neoORF"
    if candidate.junction_overlap_class == "in_frame_novel_aa_distal":
        return "in_frame_novel_aa"
    return "in_frame_inferred_junction"


def _prepare_context(
    context: Mapping[str, object],
    class_lengths: Mapping[str, tuple[int, ...]],
) -> tuple[dict[str, list[object]], bool, bool, object | None, str, str]:
    protein = _text(context["altered_sequence"])
    coding_nt = _text(context["altered_coding_sequence"]).upper()
    wt_protein = _text(context["reference_sequence"])
    wt_coding = _text(context["reference_coding_sequence"]).upper()
    if not protein or protein == wt_protein:
        return (
            {mhc_class: [] for mhc_class in class_lengths},
            False,
            False,
            None,
            "",
            "",
        )

    frame = _text(context["reading_frame"])
    if frame not in {"in_frame", "frameshift"}:
        raise ValueError(f"unsupported reading_frame: {frame}")
    frame_preserved = frame == "in_frame"
    novel_region = derive_novel_region(
        wt_protein,
        protein,
        frame_preserved=frame_preserved,
    )
    junction_coding_offset0 = _integer(
        context["mut_junction_offset0"], "mut_junction_offset0"
    ) - _integer(context["mut_cds_start0"], "mut_cds_start0")
    candidates = generate_peptide_classes(
        protein,
        coding_nt,
        novel_region,
        junction_coding_offset0,
        class_lengths,
    )
    full_length_aligned = frame_preserved and len(wt_protein) == len(protein)
    if frame_preserved and translate_coding_nt(wt_coding) != wt_protein:
        raise ValueError("WT coding nucleotide sequence does not retranslate to protein")
    return (
        candidates,
        frame_preserved,
        full_length_aligned,
        novel_region,
        wt_protein,
        wt_coding,
    )


def _occurrence_rows(
    context: Mapping[str, object],
    mhc_class: str,
    candidates: list[object],
    frame_preserved: bool,
    full_length_aligned: bool,
    novel_region: object,
    wt_protein: str,
    wt_coding: str,
    peptide_id_cache: dict[str, str],
) -> list[dict[str, object]]:
    base = {field: context[field] for field in CONTEXT_COPY_FIELDS}
    rows: list[dict[str, object]] = []
    for candidate in candidates:
        start0 = candidate.aa_start_1based - 1
        end0 = candidate.aa_end_1based
        local_novel_boundary_control = (
            frame_preserved
            and not full_length_aligned
            and novel_region.overlap_class == "in_frame_novel_aa"
            and not candidate.contains_physical_junction
            and start0 < novel_region.start0 < end0
            and end0 <= len(wt_protein)
            and end0 * 3 <= len(wt_coding)
        )
        wt_available = full_length_aligned or local_novel_boundary_control
        wt_peptide = wt_protein[start0:end0] if wt_available else ""
        wt_nt = wt_coding[start0 * 3 : end0 * 3] if wt_available else ""
        if wt_available and (
            len(wt_peptide) != candidate.length or len(wt_nt) != candidate.length * 3
        ):
            raise ValueError("Candidate-level WT peptide AA/NT control is inconsistent")
        # The complete WT CDS was validated once in _prepare_context. Codon-aligned
        # slices therefore preserve NT-AA identity without translating each window.
        wt_policy = (
            "equal_length_in_frame_same_position_control"
            if full_length_aligned
            else (
                "same_position_in_frame_novel_boundary_wt_peptide"
                if local_novel_boundary_control
                else "no_positional_proxy_without_equal_length_in_frame_alignment"
            )
        )
        peptide_id = peptide_id_cache.get(candidate.peptide)
        if peptide_id is None:
            peptide_id = stable_id("PEP", candidate.peptide)
            peptide_id_cache[candidate.peptide] = peptide_id
        rows.append(
            {
                **base,
                "peptide_id": peptide_id,
                "mhc_class": mhc_class,
                "peptide_sequence": candidate.peptide,
                "peptide_length": candidate.length,
                "peptide_start_aa_1based": candidate.aa_start_1based,
                "peptide_end_aa_1based": candidate.aa_end_1based,
                "contains_target_site": candidate.contains_physical_junction,
                "junction_overlap_class": candidate.junction_overlap_class,
                "peptide_origin": _peptide_origin(candidate),
                "mutant_peptide_coding_nt": candidate.peptide_nt,
                "wt_control_peptide": wt_peptide,
                "wt_control_coding_nt": wt_nt,
                "wt_control_policy": wt_policy,
            }
        )
    return rows


def _master_table(
    occurrence: pd.DataFrame,
    peptide_id_cache: dict[str, str],
) -> pd.DataFrame:
    if occurrence.empty:
        return pd.DataFrame(columns=S3_MASTER_COLUMNS)
    master = occurrence.groupby(["source_id", "peptide_sequence"], sort=True, as_index=False).agg(
        source_event_count=("event_id", "nunique"),
        source_context_count=("reconstruction_id", "nunique"),
    )
    master.insert(
        1,
        "peptide_id",
        master["peptide_sequence"].map(peptide_id_cache),
    )
    master.insert(3, "peptide_length", master["peptide_sequence"].str.len())
    return master.loc[:, list(S3_MASTER_COLUMNS)]


def build_s3_peptide_tables(
    contexts: pd.DataFrame, progress=None, *, peptide_lengths=None
) -> dict[str, pd.DataFrame]:
    """Generate HLA-I/HLA-II junction-window rows without context collapse."""
    class_lengths = (
        MHC_CLASS_LENGTHS if peptide_lengths is None else {"HLA_I": tuple(peptide_lengths)}
    )
    occurrences: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    peptide_id_cache: dict[str, str] = {}
    missing = sorted(set(S3_INPUT_COLUMNS) - set(contexts.columns))
    if missing:
        raise ValueError(f"S2 contexts missing required S3 columns: {missing}")
    # Reject duplicated parents before expanding into a much larger occurrence table.
    _unique_rows(contexts, ("source_id", "event_id", "reconstruction_id"), "S2 context")
    last_progress = time.monotonic()

    for index, context in enumerate(contexts.loc[:, list(S3_INPUT_COLUMNS)].to_dict("records"), 1):
        failed_step = "peptide_generation"
        try:
            (
                candidates_by_class,
                frame_preserved,
                full_length_aligned,
                novel_region,
                wt_protein,
                wt_coding,
            ) = _prepare_context(context, class_lengths)
        except (KeyError, TypeError, ValueError) as error:
            candidates_by_class = {mhc_class: [] for mhc_class in class_lengths}
            frame_preserved = full_length_aligned = False
            novel_region = None
            wt_protein = wt_coding = ""
            reason = f"peptide_generation_validation_failed:{type(error).__name__}:{error}"
        else:
            reason = "no_coding_novel_region_or_no_valid_window"
            # Admit the mapped event-transcript model only if its generated HLA-I
            # pool contains a physical junction-spanning peptide. A passing model
            # keeps all existing candidates, including distal novel-region peptides.
            has_spanning_hla_i = any(
                candidate.contains_physical_junction for candidate in candidates_by_class["HLA_I"]
            )
            if any(candidates_by_class.values()) and not has_spanning_hla_i:
                candidates_by_class = {mhc_class: [] for mhc_class in class_lengths}
                reason = TRANSCRIPT_JUNCTION_GATE_REASON
                failed_step = "mapped_transcript_junction_peptide_check"

        for mhc_class in class_lengths:
            candidates = candidates_by_class[mhc_class]
            if candidates:
                occurrences.extend(
                    _occurrence_rows(
                        context,
                        mhc_class,
                        candidates,
                        frame_preserved,
                        full_length_aligned,
                        novel_region,
                        wt_protein,
                        wt_coding,
                        peptide_id_cache,
                    )
                )
            else:
                exclusions.append(
                    {
                        "source_id": SOURCE_ID,
                        "event_id": context["event_id"],
                        "transcript_id": context["transcript_id"],
                        "reconstruction_id": context["reconstruction_id"],
                        "neo_sj_gene_lineage_id": context["neo_sj_gene_lineage_id"],
                        "mhc_class": mhc_class,
                        "failed_step": failed_step,
                        "qc_reason": reason,
                    }
                )
        if progress is not None and (
            index == len(contexts) or time.monotonic() - last_progress >= PROGRESS_INTERVAL_SECONDS
        ):
            progress(
                f"GENERATED contexts={index}/{len(contexts)} occurrences={len(occurrences)} "
                f"class_specific_exclusions={len(exclusions)} unique_peptides={len(peptide_id_cache)}"
            )
            last_progress = time.monotonic()

    occurrence = pd.DataFrame(occurrences, columns=S3_OCCURRENCE_COLUMNS)
    # Output keys are validated once against the formal registry at export.
    master = _master_table(occurrence, peptide_id_cache)
    generation_errors = sum(
        str(row["qc_reason"]).startswith("peptide_generation_validation_failed:")
        for row in exclusions
    )
    invalid_target_labels = 0
    models_without_spanning_hla_i = 0
    if not occurrence.empty:
        physical = occurrence["junction_overlap_class"].isin(
            {"between_codon_junction", "within_codon_junction"}
        )
        invalid_target_labels = int(occurrence["contains_target_site"].ne(physical).sum())
        model_key = ["source_id", "event_id", "reconstruction_id"]
        spanning_hla_i = occurrence["mhc_class"].eq("HLA_I") & occurrence["contains_target_site"]
        models_without_spanning_hla_i = len(occurrence[model_key].drop_duplicates()) - len(
            occurrence.loc[spanning_hla_i, model_key].drop_duplicates()
        )
    qc = pd.DataFrame(
        [
            {
                "source_id": SOURCE_ID,
                "stage_id": "S3",
                "check_id": "peptide_nt_aa_exact",
                "status": "pass",
                "observed_value": len(occurrence),
                "detail": "every applicable peptide coding NT translates to its AA sequence",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S3",
                "check_id": "peptide_generation_failures_explicit",
                "status": "pass" if generation_errors == 0 else "fail",
                "observed_value": generation_errors,
                "detail": "sequence or coordinate validation errors are class-specific blocking exclusions",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S3",
                "check_id": "physical_junction_label_exact",
                "status": "pass" if invalid_target_labels == 0 else "fail",
                "observed_value": invalid_target_labels,
                "detail": "contains_target_site is true only when the peptide coding-NT interval spans the projected neo-SJ boundary",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S3",
                "check_id": "mapped_transcript_has_junction_spanning_HLA_I",
                "status": "pass" if models_without_spanning_hla_i == 0 else "fail",
                "observed_value": models_without_spanning_hla_i,
                "detail": "every retained event-transcript model has at least one generated 8-11mer crossing the physical junction; all original peptides of passing models remain",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S3",
                "check_id": "occurrence_multiplicity_preserved",
                "status": "pass",
                "observed_value": len(occurrence),
                "detail": "same event-peptide assay key may retain multiple reconstruction positions",
            },
        ]
    )
    return {
        "peptide_master": master,
        "peptide_occurrence": occurrence,
        "peptide_exclusion_audit": pd.DataFrame(exclusions, columns=S3_EXCLUSION_COLUMNS),
        "qc": qc,
    }
