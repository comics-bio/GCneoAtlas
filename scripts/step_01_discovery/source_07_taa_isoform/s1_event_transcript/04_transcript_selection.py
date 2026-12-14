# Biological logic | Tumor-associated isoforms | S1 Event and transcript interpretation
# Keep each admitted source transcript and enumerate same-gene protein-coding transcripts with
# CDS evidence as comparators.
# Record unavailable coding models explicitly.
# A comparator supplies a potential alternative source of a peptide and does not inherit the
# source transcript's expression status.

"""Select each TAA source transcript and all coding same-gene comparators."""

from __future__ import annotations

import re
from typing import Iterable, Mapping


VERSIONED_ENST_PATTERN = re.compile(r"^ENST[0-9]+\.[0-9]+$")
REFERENCE_ANNOTATION_VERSION = "GENCODE_v49"


def format_taa_event_id(transcript_symbol: object) -> str:
    """Use the transcript display symbol, never its ENST, as the TAA event ID."""
    symbol = str(transcript_symbol or "").strip()
    if not symbol or any(token in symbol for token in ("|", ";", "\t", "\n", " ")):
        raise ValueError(f"Invalid TAA transcript_symbol: {transcript_symbol}")
    if VERSIONED_ENST_PATTERN.fullmatch(symbol):
        raise ValueError("TAA event_id must not repeat the versioned transcript_id")
    return symbol


def select_event_transcripts(
    admitted_transcript_ids: Iterable[str],
    registry: Mapping[str, object],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Emit source and same-gene comparator relations without cross-gene fallback."""
    by_gene: dict[str, list[object]] = {}
    for transcript in registry.values():
        by_gene.setdefault(str(transcript.gene_id), []).append(transcript)

    master: list[dict[str, object]] = []
    audit: list[dict[str, object]] = []
    for transcript_id in sorted(set(admitted_transcript_ids)):
        target = registry.get(transcript_id)
        if target is None:
            audit.append(
                {
                    "source_id": "TAA",
                    "event_id": f"unresolved:{transcript_id}",
                    "transcript_id_source": transcript_id,
                    "transcript_id": "not_applicable",
                    "transcript_selection": "exact_versioned_transcript_missing",
                    "qc_status": "fail",
                    "qc_reason": "versioned_transcript_absent_from_gencode_v49",
                }
            )
            continue

        event_id = format_taa_event_id(target.transcript_symbol)
        candidates = sorted(by_gene[str(target.gene_id)], key=lambda row: row.transcript_id)
        for transcript in candidates:
            role = (
                "source_transcript"
                if transcript.transcript_id == target.transcript_id
                else "same_gene_isoform_comparator"
            )
            if transcript.transcript_type != "protein_coding" or transcript.cds_length_nt <= 0:
                audit.append(
                    {
                        "source_id": "TAA",
                        "event_id": event_id,
                        "transcript_id_source": target.transcript_id,
                        "transcript_id": transcript.transcript_id,
                        "transcript_selection": role,
                        "qc_status": "excluded",
                        "qc_reason": "non_protein_coding_or_missing_cds",
                    }
                )
                continue
            master.append(
                {
                    "source_id": "TAA",
                    "event_id": event_id,
                    "event_key_version": "2.0.0",
                    "transcript_id": transcript.transcript_id,
                    "transcript_id_base": transcript.transcript_id_base,
                    "transcript_symbol": transcript.transcript_symbol,
                    "gene_id": transcript.gene_id,
                    "gene_symbol": transcript.gene_symbol,
                    "protein_id": transcript.protein_id,
                    "strand": transcript.strand,
                    "transcript_selection": role,
                    "reference_annotation_version": REFERENCE_ANNOTATION_VERSION,
                }
            )

    keys = [(row["source_id"], row["event_id"], row["transcript_id"]) for row in master]
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate TAA event-transcript key")
    return master, audit
