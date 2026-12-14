# Biological logic | RNA editing | S2 Sequence reconstruction
# Assemble the WT and edited context for each verified site–transcript pair and compare its
# reconstructed effect with S1.
# Require equal coding and protein lengths for a substitution.
# Preserve exact nucleotide and amino acid positions and separate failed projections
# from successful contexts.

"""Build Editing S2 sequence contexts and explicit reconstruction exclusions."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path
from typing import Mapping, Sequence

STAGE_ROOT = Path(__file__).resolve().parent
if str(STAGE_ROOT.parents[1]) not in sys.path:
    sys.path.insert(0, str(STAGE_ROOT.parents[1]))
MODELS = importlib.import_module("source_06_rna_editing.s2_sequence_context.02_transcript_models")
PROJECTION = importlib.import_module(
    "source_06_rna_editing.s2_sequence_context.03_event_projection"
)
for module, filename in (
    (MODELS, "02_transcript_models.py"),
    (PROJECTION, "03_event_projection.py"),
):
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Editing S2 module: {filename}")

TranscriptModel = MODELS.TranscriptModel
translate_nt = MODELS.translate_nt
project_event_to_cds = PROJECTION.project_event_to_cds
ALLOWED_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

PROJECTION_IDENTITY_FIELDS = (
    "event_id",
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
    "coordinate_system",
    "cds_position_1based",
    "hgvsc",
    "hgvsp",
    "protein_change",
    "changed_aa_position_1based",
    "wt_aa",
    "mutant_aa",
    "reading_frame",
    "cds_codon_position_0based",
    "academic_id",
    "genomic_ref",
    "genomic_alt",
    "transcript_ref",
    "transcript_alt",
)


def context_id(event_id: object, transcript_id: object) -> str:
    return f"Editing|{event_id}|{transcript_id}|edited_missense_cds|GENCODE_v49_CDS"


def _sequence_audit(event: Mapping[str, object], projection: Mapping[str, object]) -> None:
    wt_cds = str(projection["wt_cds"])
    mutant_cds = str(projection["mutant_cds"])
    wt_protein = str(projection["wt_protein"])
    mutant_protein = str(projection["mutant_protein"])
    cds_position = int(projection["cds_position_1based"])
    aa_position = int(projection["changed_aa_position_1based"])

    if len(wt_cds) != len(mutant_cds) or len(wt_cds) % 3:
        raise ValueError(f"Editing S2 unequal/non-coding CDS lengths: {event['event_id']}")
    if len(wt_protein) != len(mutant_protein):
        raise ValueError(f"Editing S2 missense protein lengths differ: {event['event_id']}")
    if translate_nt(wt_cds) != wt_protein or translate_nt(mutant_cds) != mutant_protein:
        raise ValueError(f"Editing S2 AA/NT reverse audit failed: {event['event_id']}")

    nt_differences = [
        index
        for index, (reference, altered) in enumerate(zip(wt_cds, mutant_cds))
        if reference != altered
    ]
    aa_differences = [
        index
        for index, (reference, altered) in enumerate(zip(wt_protein, mutant_protein))
        if reference != altered
    ]
    if nt_differences != [cds_position - 1]:
        raise ValueError(
            f"Editing S2 context is not one exact edited nucleotide: {event['event_id']}"
        )
    if aa_differences != [aa_position - 1]:
        raise ValueError(
            f"Editing S2 context is not one exact changed residue: {event['event_id']}"
        )
    if aa_position != (cds_position - 1) // 3 + 1:
        raise ValueError(f"Editing S2 CDS/AA coordinate mismatch: {event['event_id']}")
    if int(projection["cds_codon_position_0based"]) != (cds_position - 1) % 3:
        raise ValueError(f"Editing S2 codon-offset mismatch: {event['event_id']}")
    if (
        str(projection["wt_aa"]) != wt_protein[aa_position - 1]
        or str(projection["mutant_aa"]) != mutant_protein[aa_position - 1]
    ):
        raise ValueError(f"Editing S2 changed-residue identity mismatch: {event['event_id']}")
    if set(wt_protein + mutant_protein) - ALLOWED_AA:
        raise ValueError(f"Editing S2 context contains stop/ambiguous AA: {event['event_id']}")
    reference_tokens = set(str(projection["wt_reference_translation_status"]).split(";"))
    if "exact_translation_match" not in reference_tokens:
        raise ValueError(
            f"Editing S2 WT context lacks exact GENCODE protein closure: {event['event_id']}"
        )


def build_tables(
    events: Sequence[Mapping[str, object]],
    models: Sequence[TranscriptModel],
    model_status_by_transcript: Mapping[str, str] | None = None,
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Partition every S1 event-transcript row into one context or exclusion."""
    if not events:
        return (
            [],
            [],
            [
                {
                    "source_id": "Editing",
                    "stage_id": "S2",
                    "check_id": "no_s1_candidates",
                    "status": "pass",
                    "observed_value": 0,
                    "detail": "valid header-only S1 table produced zero sequence contexts",
                }
            ],
        )
    model_index: dict[str, TranscriptModel] = {}
    for model in models:
        if model.transcript_id in model_index:
            raise ValueError(f"Duplicate GENCODE transcript model in S2: {model.transcript_id}")
        model_index[model.transcript_id] = model

    contexts: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    for event in events:
        model = model_index.get(str(event["transcript_id"]))
        if model is None:
            model_status = (model_status_by_transcript or {}).get(
                str(event["transcript_id"]), "missing"
            )
            projection: dict[str, object] = {
                "qc_status": "fail",
                "qc_reason": f"transcript_model_{model_status}",
            }
        else:
            projection = project_event_to_cds(event, model)

        mismatch_fields = [
            field
            for field in PROJECTION_IDENTITY_FIELDS
            if str(projection.get(field, "")) != str(event.get(field, ""))
        ]
        if projection.get("qc_status") != "pass" or mismatch_fields:
            reason = str(projection.get("qc_reason") or "s1_s2_projection_mismatch")
            if mismatch_fields:
                reason += ":" + ";".join(mismatch_fields)
            exclusions.append(
                {
                    "source_id": "Editing",
                    "editing_site_id": event["editing_site_id"],
                    "event_id": event["event_id"],
                    "transcript_id": event["transcript_id"],
                    "projection_model": "GENCODE_v49_CDS",
                    "failed_step": "S2",
                    "qc_status": "excluded",
                    "qc_reason": reason,
                }
            )
            continue

        _sequence_audit(event, projection)
        mutant_protein = str(projection["mutant_protein"])
        changed_position = int(projection["changed_aa_position_1based"])
        contexts.append(
            {
                **dict(event),
                "context_id": context_id(event["event_id"], event["transcript_id"]),
                "context_type": "edited_missense_cds",
                "projection_model": "GENCODE_v49_CDS",
                "reading_frame": projection["reading_frame"],
                "cds_codon_position_0based": projection["cds_codon_position_0based"],
                "orf_start_aa_1based": 1,
                "orf_end_aa_1based": len(mutant_protein),
                "wt_coding_sequence": projection["wt_cds"],
                "altered_coding_sequence": projection["mutant_cds"],
                "reference_sequence": projection["wt_protein"],
                "altered_sequence": mutant_protein,
                "changed_region_start_aa_1based": changed_position,
                "changed_region_end_aa_1based": changed_position,
                "reference_protein_id": projection["reference_protein_id"],
                "reference_protein_fasta": projection["reference_protein_fasta"],
                "wt_reference_translation_status": projection["wt_reference_translation_status"],
                "cds_segments_1based_closed": projection["cds_segments_1based_closed"],
                "cds_fetch_intervals_0based_half_open": projection[
                    "cds_fetch_intervals_0based_half_open"
                ],
                "sequence_order_rule": projection["sequence_order_rule"],
                "context_qc_status": "pass",
            }
        )

    keys = [
        (
            row["event_id"],
            row["transcript_id"],
            row["context_type"],
            row["projection_model"],
            row["reading_frame"],
            row["orf_start_aa_1based"],
            row["orf_end_aa_1based"],
        )
        for row in contexts
    ]
    qc = [
        {
            "source_id": "Editing",
            "stage_id": "S2",
            "check_id": "event_input_nonempty",
            "status": "pass" if events else "fail",
            "observed_value": len(events),
            "detail": "S2 requires nonempty S1 event-transcript input",
        },
        {
            "source_id": "Editing",
            "stage_id": "S2",
            "check_id": "context_nonempty",
            "status": "pass" if contexts else "fail",
            "observed_value": len(contexts),
            "detail": "formal cohort S2 cannot complete with zero valid sequence contexts",
        },
        {
            "source_id": "Editing",
            "stage_id": "S2",
            "check_id": "event_partition_closure",
            "status": ("pass" if len(events) == len(contexts) + len(exclusions) else "fail"),
            "observed_value": (f"input={len(events)};pass={len(contexts)};fail={len(exclusions)}"),
            "detail": "every S1 event-transcript is admitted once or explicitly excluded once",
        },
        {
            "source_id": "Editing",
            "stage_id": "S2",
            "check_id": "context_key_unique",
            "status": "pass" if len(keys) == len(set(keys)) else "fail",
            "observed_value": len(keys),
            "detail": "no context collapse",
        },
        {
            "source_id": "Editing",
            "stage_id": "S2",
            "check_id": "aa_nt_roundtrip",
            "status": (
                "pass"
                if contexts
                and all(
                    translate_nt(str(row["wt_coding_sequence"])) == str(row["reference_sequence"])
                    and translate_nt(str(row["altered_coding_sequence"]))
                    == str(row["altered_sequence"])
                    for row in contexts
                )
                else "fail"
            ),
            "observed_value": len(contexts),
            "detail": "WT and MUT CDS translate exactly",
        },
        {
            "source_id": "Editing",
            "stage_id": "S2",
            "check_id": "reference_protein_exact",
            "status": (
                "pass"
                if contexts
                and all(
                    "exact_translation_match"
                    in str(row["wt_reference_translation_status"]).split(";")
                    for row in contexts
                )
                else "fail"
            ),
            "observed_value": len(contexts),
            "detail": "all admitted contexts close against same-version GENCODE protein FASTA",
        },
    ]
    return contexts, exclusions, qc
