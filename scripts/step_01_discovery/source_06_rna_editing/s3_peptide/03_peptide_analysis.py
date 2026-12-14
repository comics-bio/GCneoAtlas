# Biological logic | RNA editing | S3 Peptide generation
# Keep the peptide identity separate from all site, transcript and position occurrences.
# Count matches of the edited peptide anywhere in the full WT protein for later self screening.
# Preserve HLA-II windows in their own interface without adding them to the HLA-I
# prediction pool.

"""Build Editing HLA-I peptide tables and the HLA-II candidate interface."""

from __future__ import annotations

import importlib
from pathlib import Path
from typing import Mapping, Sequence

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S3"
# =============================================================================

STAGE_ROOT = Path(__file__).resolve().parent
GENERATION = importlib.import_module("source_06_rna_editing.s3_peptide.02_peptide_generation")
if Path(GENERATION.__file__).resolve() != (STAGE_ROOT / "02_peptide_generation.py").resolve():
    raise ImportError("Loaded unexpected Editing S3 peptide-generation module")

generate_changed_peptides_with_audit = GENERATION.generate_changed_peptides_with_audit

PEPTIDE_MASTER_COLUMNS = (
    "source_id",
    "peptide_id",
    "peptide_sequence",
    "peptide_length",
    "mhc_class",
)
OCCURRENCE_COLUMNS = (
    "source_id",
    "editing_site_id",
    "event_id",
    "context_id",
    "gene_id",
    "gene_symbol",
    "transcript_id",
    "protein_id",
    "chromosome",
    "position_1based",
    "ref",
    "alt",
    "strand",
    "editing_class",
    "editing_direction_status",
    "transcript_consequence",
    "genome_build",
    "annotation_version",
    "hgvsc",
    "hgvsp",
    "protein_change",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "changed_aa_position_1based",
    "cohort_id",
    "n_positive",
    "n_evaluable",
    "frequency",
    "frequency_level",
    "deduplication_unit",
    "denominator_definition",
    "mhc_class",
    "peptide_id",
    "peptide_sequence",
    "peptide_coding_nt",
    "wt_control_peptide",
    "wt_control_coding_nt",
    "wt_control_policy",
    "wt_mut_aa_hamming_distance",
    "wt_mut_nt_hamming_distance",
    "wt_full_length_occurrence_count",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "contains_target_site",
    "academic_id",
    "genomic_ref",
    "genomic_alt",
    "transcript_ref",
    "transcript_alt",
)
EXCLUSION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "context_id",
    "mhc_class",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "exclusion_id",
    "failed_step",
    "qc_status",
    "qc_reason",
)
PARTITION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "context_id",
    "mhc_class",
    "peptide_length",
    "n_generated_windows",
    "n_excluded_windows",
    "generation_status",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)

PEPTIDE_FIELDS = frozenset(
    {
        "mhc_class",
        "peptide_id",
        "peptide_sequence",
        "peptide_coding_nt",
        "wt_control_peptide",
        "wt_control_coding_nt",
        "wt_control_policy",
        "wt_mut_aa_hamming_distance",
        "wt_mut_nt_hamming_distance",
        "wt_full_length_occurrence_count",
        "peptide_length",
        "peptide_start_aa_1based",
        "peptide_end_aa_1based",
        "contains_target_site",
    }
)


def _lineage(context: Mapping[str, object]) -> dict[str, object]:
    return {
        field: context.get(field, "") for field in OCCURRENCE_COLUMNS if field not in PEPTIDE_FIELDS
    }


def count_overlapping_occurrences(sequence: str, candidate: str) -> int:
    """Count exact overlapping occurrences of a candidate in one WT protein."""
    return sum(
        sequence.startswith(candidate, start)
        for start in range(max(0, len(sequence) - len(candidate) + 1))
    )


def build_s3_tables(
    contexts: Sequence[Mapping[str, object]],
    hla_i_lengths: Sequence[int],
    hla_ii_lengths: Sequence[int],
) -> dict[str, list[dict[str, object]]]:
    """Build every requested context-by-length partition without silent drops."""
    hla_i: list[dict[str, object]] = []
    hla_ii: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    partitions: list[dict[str, object]] = []

    for context in contexts:
        changed_index = int(context["changed_region_start_aa_1based"]) - 1
        for mhc_class, lengths, destination in (
            ("HLA_I", hla_i_lengths, hla_i),
            ("HLA_II", hla_ii_lengths, hla_ii),
        ):
            for length in lengths:
                peptides, rejected = generate_changed_peptides_with_audit(
                    str(context["reference_sequence"]),
                    str(context["altered_sequence"]),
                    str(context["wt_coding_sequence"]),
                    str(context["altered_coding_sequence"]),
                    changed_index,
                    (int(length),),
                )
                for peptide in peptides:
                    candidate = str(peptide["peptide_sequence"])
                    reference = str(context["reference_sequence"])
                    destination.append(
                        {
                            **_lineage(context),
                            "mhc_class": mhc_class,
                            "peptide_id": f"Editing|{candidate}",
                            "wt_full_length_occurrence_count": (
                                count_overlapping_occurrences(reference, candidate)
                            ),
                            **peptide,
                        }
                    )

                for rejected_index, rejected_row in enumerate(rejected, start=1):
                    start = rejected_row.get("peptide_start_aa_1based", "")
                    end = rejected_row.get("peptide_end_aa_1based", "")
                    reason = str(rejected_row["qc_reason"])
                    exclusions.append(
                        {
                            "source_id": SOURCE_ID,
                            "event_id": context["event_id"],
                            "transcript_id": context["transcript_id"],
                            "context_id": context["context_id"],
                            "mhc_class": mhc_class,
                            "peptide_length": length,
                            "peptide_start_aa_1based": start,
                            "peptide_end_aa_1based": end,
                            "exclusion_id": (
                                f"{context['context_id']}|{mhc_class}|L{length}|"
                                f"{start}-{end}|{rejected_index}|{reason}"
                            ),
                            "failed_step": STAGE_ID,
                            "qc_status": "excluded",
                            "qc_reason": reason,
                        }
                    )

                if peptides:
                    generation_status = "generated"
                elif rejected:
                    generation_status = "all_candidate_windows_excluded"
                else:
                    generation_status = "no_candidate_window"
                    reason = "no_valid_changed_site_peptide_window"
                    exclusions.append(
                        {
                            "source_id": SOURCE_ID,
                            "event_id": context["event_id"],
                            "transcript_id": context["transcript_id"],
                            "context_id": context["context_id"],
                            "mhc_class": mhc_class,
                            "peptide_length": length,
                            "peptide_start_aa_1based": "",
                            "peptide_end_aa_1based": "",
                            "exclusion_id": (
                                f"{context['context_id']}|{mhc_class}|L{length}|0-0|{reason}"
                            ),
                            "failed_step": STAGE_ID,
                            "qc_status": "excluded",
                            "qc_reason": reason,
                        }
                    )

                partitions.append(
                    {
                        "source_id": SOURCE_ID,
                        "event_id": context["event_id"],
                        "transcript_id": context["transcript_id"],
                        "context_id": context["context_id"],
                        "mhc_class": mhc_class,
                        "peptide_length": length,
                        "n_generated_windows": len(peptides),
                        "n_excluded_windows": len(rejected) + int(not peptides and not rejected),
                        "generation_status": generation_status,
                    }
                )

    master_by_key: dict[tuple[str, str, int], dict[str, object]] = {}
    for row in hla_i:
        key = (
            str(row["source_id"]),
            str(row["peptide_sequence"]),
            int(row["peptide_length"]),
        )
        master_by_key.setdefault(
            key,
            {
                "source_id": row["source_id"],
                "peptide_id": row["peptide_id"],
                "peptide_sequence": row["peptide_sequence"],
                "peptide_length": row["peptide_length"],
                "mhc_class": "HLA_I",
            },
        )

    return {
        "peptide_master": [master_by_key[key] for key in sorted(master_by_key)],
        "occurrence": hla_i,
        "hla_ii_interface": hla_ii,
        "exclusion": exclusions,
        "partition": partitions,
    }
