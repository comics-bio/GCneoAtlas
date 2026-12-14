# Biological logic | Gene fusions | S2 Sequence reconstruction
# Check the directional source record and admitted partner models before creating a
# coding context.
# Link accepted translations to their precise breakpoints and route unsupported or ambiguous
# records to the exclusion evidence.
# Missing sequence cannot be bridged with invented residues.

"""Build Fusion S2 context, exclusion, QC and source-lineage tables."""

from __future__ import annotations

import importlib
import sys
from collections import Counter
from pathlib import Path

STAGE_ROOT = Path(__file__).resolve().parent


def _load_local(filename: str, module_name: str):
    """Load one same-directory numbered script under a source-specific name."""
    if module_name in sys.modules:
        return sys.modules[module_name]
    source_root = STAGE_ROOT.parent
    if str(source_root) not in sys.path:
        sys.path.insert(0, str(source_root))
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Fusion S2 module for {filename}")
    return module


INPUT_DATA = _load_local("01_input_data.py", "s2_sequence_context.01_input_data")
TRANSCRIPTS = _load_local("02_transcript_models.py", "s2_sequence_context.02_transcript_models")
RECONSTRUCTION = _load_local(
    "03_junction_reconstruction.py", "s2_sequence_context.03_junction_reconstruction"
)

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
STAGE_ID = "S2"
CONTEXT_TYPE = "fusion_junction"
PROJECTION_MODEL = "arriba_caller_context"
# =============================================================================

CONTEXT_KEY_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
)
CONTEXT_COLUMNS = (
    "source_id",
    "gene_symbol",
    "gene_symbol_5prime",
    "gene_symbol_3prime",
    "event_id",
    "genome_build",
    "chromosome_5prime",
    "breakpoint_5prime_1based",
    "strand_5prime",
    "gene_strand_5prime",
    "fusion_strand_5prime",
    "chromosome_3prime",
    "breakpoint_3prime_1based",
    "strand_3prime",
    "gene_strand_3prime",
    "fusion_strand_3prime",
    "fusion_direction",
    "transcript_symbol_5prime",
    "transcript_symbol_3prime",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "context_type",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "target_position_aa_1based",
    "junction_offset_nt_0based",
    "junction_left_aa_count",
    "junction_codon_aa_1based",
    "reference_sequence",
    "altered_sequence",
    "reference_coding_sequence",
    "altered_coding_sequence",
    "context_qc_status",
    "source_record_count",
)
EXCLUSION_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "projection_model",
    "failed_step",
    "qc_reason",
    "source_record_locator",
    "cohort_id",
    "patient_id",
    "sample_id",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)
SOURCE_MAP_COLUMNS = CONTEXT_KEY_COLUMNS + (
    "junction_offset_nt_0based",
    "source_record_locator",
    "cohort_id",
    "patient_id",
    "sample_id",
)


def source_record_partition_counts(
    carriers: list[dict[str, str]],
    source_map: list[dict[str, object]],
    exclusions: list[dict[str, object]],
) -> dict[str, int]:
    """Report the S2 admitted source-record grain and explicit partition."""
    n_pass = len(source_map)
    n_fail = len(exclusions)
    n_input = n_pass + n_fail
    if n_input > len(carriers):
        raise ValueError("Fusion S2 source-record counts exceed S0 carrier relations")
    return {
        "n_input": n_input,
        "n_pass": n_pass,
        "n_fail": n_fail,
        "n_not_admitted_by_s1": len(carriers) - n_input,
    }


def index_admitted_pairs(
    transcript_pairs: list[dict[str, str]],
) -> dict[tuple[str, str, str], dict[str, str]]:
    """Index S1 pairs without silently overwriting duplicate biological keys."""
    admitted: dict[tuple[str, str, str], dict[str, str]] = {}
    for row in transcript_pairs:
        key = (
            row["event_id"],
            row["transcript_id_5prime"],
            row["transcript_id_3prime"],
        )
        if key in admitted:
            raise ValueError(f"Duplicate Fusion S1 transcript-pair key: {key}")
        admitted[key] = row
    return admitted


def validate_partner_reference(
    carrier: dict[str, str],
    source_key: tuple[str, str],
    suffix: str,
    evidence: dict[str, str],
) -> None:
    """Protect exact version, contig and strand for one transcript partner."""
    transcript_id = carrier[f"transcript_id_{suffix}"]
    if transcript_id == "intergenic":
        return
    expected = {
        "transcript_id_reference": transcript_id,
        "transcript_contig": carrier[f"chromosome_{suffix}"],
        "transcript_strand": carrier[f"gene_strand_{suffix}"],
    }
    drift = [
        field for field, value in expected.items() if str(evidence.get(field, "")) != str(value)
    ]
    if drift:
        raise ValueError(
            "Fusion transcript reference identity differs from sealed S0/S1: "
            f"{source_key};partner={suffix};transcript={transcript_id};fields={drift}"
        )


def build_tables(
    carriers: list[dict[str, str]],
    transcript_pairs: list[dict[str, str]],
    event_lookup: dict[tuple[str, str], dict[str, str]],
    junction_lookup: dict[tuple[str, str, str], dict[str, str]],
    transcript_models: dict[str, dict[str, object]],
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Reconstruct every S1-admitted caller record and retain full lineage."""
    admitted_pairs = index_admitted_pairs(transcript_pairs)
    contexts: dict[tuple[str, ...], dict[str, object]] = {}
    context_counts: Counter[tuple[str, ...]] = Counter()
    source_map: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    attempted = 0

    for carrier in carriers:
        pair_key = (
            carrier["event_id"],
            carrier.get("transcript_id_5prime", ""),
            carrier.get("transcript_id_3prime", ""),
        )
        if pair_key not in admitted_pairs:
            continue
        attempted += 1
        locator = carrier["source_record_locator"]
        source_key = (carrier["cohort_id"], locator)
        source = event_lookup.get(source_key)
        if source is None:
            raise ValueError(f"S0 carrier missing from registered event masters: {source_key}")
        caller_identity = INPUT_DATA.formal_event_fields(source)
        directional_fields = (
            "event_id",
            "gene_symbol_5prime",
            "gene_symbol_3prime",
            "chromosome_5prime",
            "breakpoint_5prime_1based",
            "gene_strand_5prime",
            "fusion_strand_5prime",
            "chromosome_3prime",
            "breakpoint_3prime_1based",
            "gene_strand_3prime",
            "fusion_strand_3prime",
        )
        directional_drift = [
            field
            for field in directional_fields
            if str(caller_identity[field]) != str(carrier[field])
        ]
        if directional_drift:
            raise ValueError(
                "Fusion caller direction/breakpoint identity differs from sealed S0: "
                f"{source_key};fields={directional_drift}"
            )

        junction = junction_lookup.get((carrier["cohort_id"], carrier["sample_id"], locator), {})
        fusion_transcript = str(junction.get("fusion_transcript", "")).strip()
        if not fusion_transcript:
            fusion_transcript = str(source.get("fusion_transcript", ""))
        caller_peptide = str(junction.get("peptide_sequence_raw", "")).strip()
        if not caller_peptide:
            caller_peptide = str(junction.get("peptide_sequence", "")).strip()
        if not caller_peptide:
            caller_peptide = str(source.get("peptide_sequence", ""))
        reconstruction = RECONSTRUCTION.reconstruct_caller_context(
            fusion_transcript, caller_peptide
        )

        partner1 = TRANSCRIPTS.transcript_evidence(
            carrier["transcript_id_5prime"],
            source.get("breakpoint1", ""),
            transcript_models,
        )
        partner2 = TRANSCRIPTS.transcript_evidence(
            carrier["transcript_id_3prime"],
            source.get("breakpoint2", ""),
            transcript_models,
        )
        validate_partner_reference(carrier, source_key, "5prime", partner1)
        validate_partner_reference(carrier, source_key, "3prime", partner2)

        classification_row = {
            **source,
            **reconstruction,
            "transcript_id1": carrier["transcript_id_5prime"],
            "transcript_id2": carrier["transcript_id_3prime"],
            "gene_biotype1": partner1["gene_biotype"],
            "gene_biotype2": partner2["gene_biotype"],
            "breakpoint1_region": partner1["breakpoint_region"],
            "breakpoint2_region": partner2["breakpoint_region"],
        }
        orf_stratum = TRANSCRIPTS.classify_orf_stratum(classification_row)
        if reconstruction["reconstruction_status"] != "pass" or orf_stratum not in {
            "primary",
            "review",
        }:
            reason = str(reconstruction.get("exclusion_reason", "")).strip()
            if not reason:
                reason = f"orf_stratum_{orf_stratum}"
            exclusions.append(
                {
                    "source_id": SOURCE_ID,
                    "event_id": carrier["event_id"],
                    "transcript_id_5prime": carrier["transcript_id_5prime"] or "missing",
                    "transcript_id_3prime": carrier["transcript_id_3prime"] or "missing",
                    "projection_model": PROJECTION_MODEL,
                    "failed_step": "sequence_context_reconstruction",
                    "qc_reason": reason,
                    "source_record_locator": locator,
                    "cohort_id": carrier["cohort_id"],
                    "patient_id": carrier["patient_id"],
                    "sample_id": carrier["sample_id"],
                }
            )
            continue

        RECONSTRUCTION.validate_reconstruction(reconstruction)
        protein = str(reconstruction["protein"])
        coding_nt = str(reconstruction["coding_nt"])
        frame = int(reconstruction["translation_frame"])
        boundary = reconstruction.get("junction_boundary_aa0", "")
        codon = reconstruction.get("junction_codon_aa0", "")
        if boundary != "":
            left_count = int(boundary)
            target_position = max(1, left_count)
            codon_1based: object = "not_applicable"
        else:
            left_count = int(codon)
            target_position = int(codon) + 1
            codon_1based = int(codon) + 1

        pair = admitted_pairs[pair_key]
        key_values = {
            "source_id": SOURCE_ID,
            "event_id": carrier["event_id"],
            "transcript_id_5prime": carrier["transcript_id_5prime"],
            "transcript_id_3prime": carrier["transcript_id_3prime"],
            "context_type": CONTEXT_TYPE,
            "projection_model": PROJECTION_MODEL,
            "reading_frame": frame,
            "orf_start_aa_1based": 1,
            "orf_end_aa_1based": len(protein),
        }
        context_key = tuple(str(key_values[field]) for field in CONTEXT_KEY_COLUMNS)
        context_row = {
            "source_id": SOURCE_ID,
            "gene_symbol": carrier["gene_symbol"],
            "gene_symbol_5prime": carrier["gene_symbol_5prime"],
            "gene_symbol_3prime": carrier["gene_symbol_3prime"],
            "event_id": carrier["event_id"],
            **{
                field: carrier[field]
                for field in (
                    "genome_build",
                    "chromosome_5prime",
                    "breakpoint_5prime_1based",
                    "strand_5prime",
                    "gene_strand_5prime",
                    "fusion_strand_5prime",
                    "chromosome_3prime",
                    "breakpoint_3prime_1based",
                    "strand_3prime",
                    "gene_strand_3prime",
                    "fusion_strand_3prime",
                    "fusion_direction",
                )
            },
            "transcript_symbol_5prime": pair["transcript_symbol_5prime"],
            "transcript_symbol_3prime": pair["transcript_symbol_3prime"],
            **{
                field: key_values[field]
                for field in CONTEXT_KEY_COLUMNS
                if field not in {"source_id", "event_id"}
            },
            "target_position_aa_1based": target_position,
            "junction_offset_nt_0based": int(reconstruction["junction_nt0"]),
            "junction_left_aa_count": left_count,
            "junction_codon_aa_1based": codon_1based,
            "reference_sequence": "",
            "altered_sequence": protein,
            "reference_coding_sequence": "",
            "altered_coding_sequence": coding_nt,
            "context_qc_status": "pass",
        }
        prior = contexts.setdefault(context_key, context_row)
        if prior != context_row:
            raise ValueError(
                "Fusion formal context key collision with different sequence; "
                f"structured key must be expanded: {context_key}"
            )
        context_counts[context_key] += 1
        source_map.append(
            {
                **key_values,
                "junction_offset_nt_0based": int(reconstruction["junction_nt0"]),
                "source_record_locator": locator,
                "cohort_id": carrier["cohort_id"],
                "patient_id": carrier["patient_id"],
                "sample_id": carrier["sample_id"],
            }
        )

    context_rows = [
        {**contexts[key], "source_record_count": context_counts[key]} for key in sorted(contexts)
    ]
    source_relation_keys = {
        tuple(str(row[field]) for field in SOURCE_MAP_COLUMNS) for row in source_map
    }
    if len(source_relation_keys) != len(source_map):
        raise ValueError("Duplicate context-source relation; no silent deduplication allowed")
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
                "all_attempted_contexts_partitioned",
                ("pass" if len(source_map) + len(exclusions) == attempted else "fail"),
                f"attempted={attempted};pass={len(source_map)};fail={len(exclusions)}",
                "every admitted caller transcript pair is a valid context or an explicit exclusion",
            ),
            (
                "formal_context_keys_unique",
                "pass",
                len(context_rows),
                "context identity uses paired ENST projection frame and ORF boundaries",
            ),
            (
                "context_source_lineage_complete",
                "pass",
                len(source_map),
                "every collapsed context retains source record patient and sample relation",
            ),
            (
                "translation_and_junction_qc_pass",
                "pass",
                len(context_rows),
                "all formal contexts reproduce caller protein and preserve one junction marker",
            ),
        )
    ]
    return context_rows, exclusions, qc, source_map
