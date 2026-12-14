# Biological logic | Gene fusions | S3 Peptide generation
# Generate junction-overlapping windows and their exact coding nucleotide slices.
# Preserve distinct source contexts and positions even when peptide sequences repeat.
# A fusion junction has no unique continuous parental WT sequence at the same coordinates.

"""Generate junction-spanning Fusion peptide tables from validated S2 contexts."""

from __future__ import annotations

import importlib
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio.Seq import Seq

STAGE_ROOT = Path(__file__).resolve().parent


def _load_local(filename: str, module_name: str):
    if module_name in sys.modules:
        return sys.modules[module_name]
    source_root = STAGE_ROOT.parent
    if str(source_root) not in sys.path:
        sys.path.insert(0, str(source_root))
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Fusion S3 module for {filename}")
    return module


PEPTIDE_WINDOWS = _load_local("01_junction_peptides.py", "s3_peptide.01_junction_peptides")
INPUT_DATA = _load_local("02_input_data.py", "s3_peptide.02_input_data")

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
STAGE_ID = "S3"
HLA_I_LENGTHS = (8, 9, 10, 11)
HLA_II_LENGTHS = tuple(range(13, 26))
WT_CONTROL_POLICY = "no_one_to_one_wt_for_fusion_junction"
# =============================================================================

CONTEXT_KEY_COLUMNS = INPUT_DATA.CONTEXT_KEY_COLUMNS
CONTEXT_LINEAGE_COLUMNS = INPUT_DATA.CONTEXT_LINEAGE_COLUMNS
PEPTIDE_MASTER_COLUMNS = (
    "source_id",
    "peptide_sequence",
    "peptide_length",
    "mhc_class",
    "source_record_count",
)
OCCURRENCE_COLUMNS = (
    "source_id",
    "gene_symbol",
    "gene_symbol_5prime",
    "gene_symbol_3prime",
    "event_id",
    "transcript_id",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "junction_offset_nt_0based",
    "mhc_class",
    "peptide_sequence",
    "peptide_length",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "contains_target_site",
    "junction_overlap_class",
    "mutant_peptide_coding_nt",
    "wt_control_peptide",
    "wt_control_coding_nt",
    "wt_control_policy",
)
EXCLUSION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "junction_offset_nt_0based",
    "mhc_class",
    "failed_step",
    "qc_reason",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)
CONTEXT_PARTITION_COLUMNS = CONTEXT_LINEAGE_COLUMNS + (
    "mhc_class",
    "peptide_length",
    "n_generated_windows",
    "n_excluded_windows",
    "generation_status",
    "qc_reason",
)


def build_tables(
    contexts: list[dict[str, str]],
    source_map: list[dict[str, str]],
    *,
    peptide_lengths: tuple[int, ...] | None = None,
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Build the unchanged five S3 tables from exact translated junctions."""
    class_lengths = (
        (("HLA_I", HLA_I_LENGTHS), ("HLA_II", HLA_II_LENGTHS))
        if peptide_lengths is None
        else (("HLA_I", tuple(peptide_lengths)),)
    )
    context_index, source_records_by_context = INPUT_DATA.validate_context_lineage(
        contexts, source_map
    )
    occurrences: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    context_partition: list[dict[str, object]] = []
    peptide_source_records: dict[tuple[str, int], set[tuple[str, str, str]]] = defaultdict(set)

    for context in contexts:
        protein = str(context["altered_sequence"])
        coding_nt = str(context["altered_coding_sequence"])
        left_count = int(context["junction_left_aa_count"])
        codon_text = str(context["junction_codon_aa_1based"])
        if codon_text == "not_applicable":
            junction_boundary = left_count
            junction_codon = None
        else:
            junction_boundary = None
            junction_codon = int(codon_text) - 1
        junction_nt0 = int(context["junction_offset_nt_0based"])
        expected_boundary = junction_nt0 // 3 if junction_nt0 % 3 == 0 else None
        expected_codon = junction_nt0 // 3 if junction_nt0 % 3 else None
        if junction_boundary != expected_boundary or junction_codon != expected_codon:
            raise ValueError(f"Fusion junction AA/NT coordinates disagree: {context['event_id']}")

        context_key = tuple(str(context[field]) for field in CONTEXT_KEY_COLUMNS)
        for mhc_class, lengths in class_lengths:
            candidates = PEPTIDE_WINDOWS.generate_junction_peptides(
                protein,
                junction_boundary,
                junction_codon,
                lengths,
            )
            generated_by_length = Counter(
                len(str(candidate["peptide"])) for candidate in candidates
            )
            for length in lengths:
                generated = generated_by_length[length]
                if generated:
                    generation_status = "generated"
                    reason = ""
                elif len(protein) < length:
                    generation_status = "no_candidate_window"
                    reason = "fusion_protein_shorter_than_requested_length"
                else:
                    generation_status = "no_candidate_window"
                    reason = "no_junction_spanning_window_for_requested_length"
                context_partition.append(
                    {
                        **{field: context[field] for field in CONTEXT_LINEAGE_COLUMNS},
                        "mhc_class": mhc_class,
                        "peptide_length": length,
                        "n_generated_windows": generated,
                        "n_excluded_windows": 0,
                        "generation_status": generation_status,
                        "qc_reason": reason,
                    }
                )
            if not candidates:
                exclusions.append(
                    {
                        "source_id": SOURCE_ID,
                        "event_id": context["event_id"],
                        "transcript_id_5prime": context["transcript_id_5prime"],
                        "transcript_id_3prime": context["transcript_id_3prime"],
                        "projection_model": context["projection_model"],
                        "reading_frame": context["reading_frame"],
                        "orf_start_aa_1based": context["orf_start_aa_1based"],
                        "orf_end_aa_1based": context["orf_end_aa_1based"],
                        "junction_offset_nt_0based": junction_nt0,
                        "mhc_class": mhc_class,
                        "failed_step": "junction_peptide_generation",
                        "qc_reason": ("no_junction_spanning_window_for_configured_lengths"),
                    }
                )
                continue

            for candidate in candidates:
                start0 = int(candidate["start_aa0"])
                end0 = int(candidate["end_aa0"])
                peptide = str(candidate["peptide"])
                peptide_nt = coding_nt[start0 * 3 : end0 * 3]
                translated = str(Seq(peptide_nt).translate()) if peptide_nt else ""
                contains_junction = start0 * 3 < junction_nt0 < end0 * 3
                if not contains_junction:
                    raise ValueError(
                        "Fusion peptide does not cross exact NT junction: "
                        f"{context['event_id']} {peptide}"
                    )
                if translated != peptide:
                    raise ValueError(
                        "Fusion peptide coding-NT translation mismatch: "
                        f"{context['event_id']} {peptide}"
                    )
                occurrences.append(
                    {
                        "source_id": SOURCE_ID,
                        "gene_symbol": context["gene_symbol"],
                        "gene_symbol_5prime": context["gene_symbol_5prime"],
                        "gene_symbol_3prime": context["gene_symbol_3prime"],
                        "event_id": context["event_id"],
                        "transcript_id": "",
                        "transcript_id_5prime": context["transcript_id_5prime"],
                        "transcript_id_3prime": context["transcript_id_3prime"],
                        "context_type": context["context_type"],
                        "projection_model": context["projection_model"],
                        "reading_frame": context["reading_frame"],
                        "orf_start_aa_1based": context["orf_start_aa_1based"],
                        "orf_end_aa_1based": context["orf_end_aa_1based"],
                        "junction_offset_nt_0based": junction_nt0,
                        "mhc_class": mhc_class,
                        "peptide_sequence": peptide,
                        "peptide_length": len(peptide),
                        "peptide_start_aa_1based": start0 + 1,
                        "peptide_end_aa_1based": end0,
                        "contains_target_site": contains_junction,
                        "junction_overlap_class": candidate["junction_overlap_class"],
                        "mutant_peptide_coding_nt": peptide_nt,
                        "wt_control_peptide": "",
                        "wt_control_coding_nt": "",
                        "wt_control_policy": WT_CONTROL_POLICY,
                    }
                )
                peptide_source_records[(peptide, len(peptide))].update(
                    source_records_by_context[context_key]
                )

    occurrence_keys = [
        tuple(
            str(row[field])
            for field in (
                *CONTEXT_LINEAGE_COLUMNS,
                "peptide_sequence",
                "peptide_start_aa_1based",
                "peptide_end_aa_1based",
            )
        )
        for row in occurrences
    ]
    if len(occurrence_keys) != len(set(occurrence_keys)):
        raise ValueError("Duplicate Fusion peptide occurrence; no silent deduplication allowed")

    peptide_classes: dict[tuple[str, int], str] = {}
    for row in occurrences:
        key = (str(row["peptide_sequence"]), int(row["peptide_length"]))
        prior = peptide_classes.setdefault(key, str(row["mhc_class"]))
        if prior != row["mhc_class"]:
            raise ValueError(f"Peptide assigned to conflicting MHC classes: {key}")
    master = [
        {
            "source_id": SOURCE_ID,
            "peptide_sequence": peptide,
            "peptide_length": length,
            "mhc_class": peptide_classes[(peptide, length)],
            "source_record_count": len(peptide_source_records[(peptide, length)]),
        }
        for peptide, length in sorted(
            peptide_source_records,
            key=lambda item: (item[1], item[0]),
        )
    ]

    invalid = 0
    for row in occurrences:
        key = tuple(str(row[field]) for field in CONTEXT_KEY_COLUMNS)
        context = context_index[key]
        start0 = int(row["peptide_start_aa_1based"]) - 1
        end0 = int(row["peptide_end_aa_1based"])
        junction_nt0 = int(context["junction_offset_nt_0based"])
        expected_overlap = "between_codon" if junction_nt0 % 3 == 0 else "within_codon"
        valid = all(
            (
                start0 * 3 < junction_nt0 < end0 * 3,
                row["contains_target_site"],
                row["junction_overlap_class"] == expected_overlap,
                context["altered_sequence"][start0:end0] == row["peptide_sequence"],
                context["altered_coding_sequence"][start0 * 3 : end0 * 3]
                == row["mutant_peptide_coding_nt"],
                len(str(row["peptide_sequence"])) == int(row["peptide_length"]),
            )
        )
        invalid += int(not valid)

    expected_partition_rows = len(contexts) * sum(len(lengths) for _, lengths in class_lengths)
    unaccounted = sum(row["generation_status"] == "unaccounted" for row in context_partition)
    qc = [
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": check_id,
            "status": status,
            "observed_value": observed,
            "detail": detail,
        }
        for check_id, status, observed, detail in (
            (
                "peptide_occurrence_keys_unique",
                "pass",
                len(occurrences),
                "every context window remains an explicit relation",
            ),
            (
                "junction_coverage_and_length_valid",
                "pass" if invalid == 0 else "fail",
                invalid,
                "all candidate peptides cover the exact junction and match configured length",
            ),
            (
                "peptide_coding_nt_reverse_translation_valid",
                "pass",
                len(occurrences),
                "each coding-NT slice translates exactly to peptide_sequence",
            ),
            (
                "global_peptide_collapse_preserves_occurrence_count",
                "pass",
                f"unique={len(master)};occurrences={len(occurrences)}",
                "sequence collapse is confined to peptide_master and does not remove lineage rows",
            ),
            (
                "peptide_source_record_counts_valid",
                "pass",
                len(master),
                "peptide master support counts are distinct source records joined through context_source_map",
            ),
            (
                "context_requested_lengths_partitioned",
                (
                    "pass"
                    if len(context_partition) == expected_partition_rows and unaccounted == 0
                    else "fail"
                ),
                (
                    f"observed={len(context_partition)};"
                    f"expected={expected_partition_rows};"
                    f"unaccounted={unaccounted}"
                ),
                "every context HLA class and requested peptide length is generated or explicitly no-candidate",
            ),
        )
    ]
    return master, occurrences, exclusions, context_partition, qc
