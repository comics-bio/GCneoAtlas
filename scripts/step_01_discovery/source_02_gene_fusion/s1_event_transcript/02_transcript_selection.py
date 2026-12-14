# Biological logic | Gene fusions | S1 Event and transcript interpretation
# Examine each S0-admitted caller record in its 5′ to 3′ order.
# Require the specified transcript version for each genic partner or a consistent
# explicit intergenic label.
# A missing or mismatched transcript cannot be silently replaced by another isoform.

"""Validate paired caller transcripts for shared Fusion events.

The biological unit is one S0-admitted caller source record. A source record
enters the S1 master only when both directional partners resolve to a caller-
specified versioned ENST or an explicit intergenic sentinel.
"""

from __future__ import annotations

import importlib
from collections import Counter

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
TRANSCRIPT_SELECTION = "caller_paired_transcripts"
# =============================================================================

INPUT_DATA = importlib.import_module("01_input_data")

EVENT_FIELDS = (
    "source_id",
    "gene_symbol",
    "gene_symbol_5prime",
    "gene_symbol_3prime",
    "event_id",
    "event_key_version",
    "genome_build",
    "chromosome_5prime",
    "breakpoint_5prime_1based",
    "strand_5prime",
    "chromosome_3prime",
    "breakpoint_3prime_1based",
    "strand_3prime",
    "gene_strand_5prime",
    "gene_strand_3prime",
    "fusion_strand_5prime",
    "fusion_strand_3prime",
    "fusion_direction",
)
MASTER_COLUMNS = EVENT_FIELDS + (
    "transcript_symbol_5prime",
    "transcript_symbol_3prime",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "transcript_selection",
    "source_record_count",
)
AUDIT_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_source",
    "transcript_id",
    "transcript_selection",
    "failed_step",
    "qc_reason",
    "source_record_count",
)


def resolve_transcript(
    source_id: str,
    registry: dict[str, object],
) -> tuple[object | None, str]:
    """Require the exact caller version in the pinned GENCODE registry."""
    text = str(source_id or "").strip()
    if not text:
        return None, "missing_caller_transcript"
    if not text.startswith("ENST") or "." not in text:
        return None, "caller_transcript_not_versioned_enst"
    record = registry.get(text.split(".", 1)[0])
    if record is None:
        return None, "caller_transcript_absent_from_gencode_v49"
    transcript_id = (
        str(record["transcript_id"])
        if isinstance(record, dict)
        else str(getattr(record, "transcript_id"))
    )
    if transcript_id != text:
        return None, f"caller_transcript_version_mismatch:{transcript_id}"
    return record, "caller_versioned_enst_validated"


def resolve_partner_transcript(
    source_id: str,
    partner_symbol: str,
    registry: dict[str, object],
) -> tuple[str, str, str]:
    """Resolve one partner to a versioned ENST or intergenic sentinel."""
    text = str(source_id or "").strip()
    gene = str(partner_symbol or "").strip().lower()
    if text == "intergenic":
        if gene != "intergenic":
            return "", "", "intergenic_transcript_sentinel_without_intergenic_partner"
        return "intergenic", "intergenic", "caller_intergenic_partner"
    record, reason = resolve_transcript(text, registry)
    if record is None:
        return "", "", reason
    transcript_id = (
        str(record["transcript_id"])
        if isinstance(record, dict)
        else str(getattr(record, "transcript_id"))
    )
    transcript_symbol = (
        str(record["transcript_symbol"])
        if isinstance(record, dict)
        else str(getattr(record, "transcript_symbol"))
    )
    return transcript_id, transcript_symbol, reason


def included_event_ids(membership: list[dict[str, str]]) -> set[str]:
    """Return the HLA-independent S0 shared/public event set."""
    return {
        row["event_id"]
        for row in membership
        if row["source_id"] == SOURCE_ID and row["frequency_gate_status"] == "included"
    }


def source_record_partition_counts(
    carriers: list[dict[str, str]],
    membership: list[dict[str, str]],
    master: list[dict[str, object]],
) -> dict[str, int]:
    """Report S1 patient-source-record admission without mixing S0 exclusions."""
    included = included_event_ids(membership)
    n_input = sum(row["event_id"] in included for row in carriers)
    n_pass = sum(int(row["source_record_count"]) for row in master)
    n_fail = n_input - n_pass
    if n_fail < 0 or n_pass + n_fail != n_input:
        raise ValueError("Fusion S1 source-record counts do not conserve")
    return {
        "n_input": n_input,
        "n_pass": n_pass,
        "n_fail": n_fail,
        "n_gated_out": len(carriers) - n_input,
    }


def build_transcript_tables(
    carriers: list[dict[str, str]],
    membership: list[dict[str, str]],
    transcript_registry: dict[str, object],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Build paired-transcript relations and explicit partner-level audit rows."""
    included = included_event_ids(membership)
    relation_counts: Counter[tuple[str, str, str]] = Counter()
    relation_identity: dict[tuple[str, str, str], dict[str, str]] = {}
    audit_counts: Counter[tuple[str, str, str, str, str]] = Counter()
    audit_reason: dict[tuple[str, str, str, str, str], tuple[str, str]] = {}

    for row in carriers:
        if row["event_id"] not in included:
            continue
        left_source = row.get("transcript_id_5prime", "")
        right_source = row.get("transcript_id_3prime", "")
        left_id, left_symbol, left_reason = resolve_partner_transcript(
            left_source,
            row["gene_symbol_5prime"],
            transcript_registry,
        )
        right_id, right_symbol, right_reason = resolve_partner_transcript(
            right_source,
            row["gene_symbol_3prime"],
            transcript_registry,
        )
        for side, source_value, resolved_id, reason in (
            ("caller_5prime", left_source, left_id, left_reason),
            ("caller_3prime", right_source, right_id, right_reason),
        ):
            source_key = str(source_value or "").strip() or "missing"
            resolved_key = resolved_id or "unresolved"
            key = (SOURCE_ID, row["event_id"], source_key, resolved_key, side)
            audit_counts[key] += 1
            audit_reason[key] = (
                "not_applicable" if resolved_id else "transcript_admission",
                reason,
            )
        if not left_id or not right_id:
            continue

        key = (row["event_id"], left_id, right_id)
        relation_counts[key] += 1
        identity = {
            **{field: row[field] for field in EVENT_FIELDS},
            "transcript_symbol_5prime": left_symbol,
            "transcript_symbol_3prime": right_symbol,
        }
        prior = relation_identity.setdefault(key, identity)
        if prior != identity:
            raise ValueError(f"Conflicting event identity for paired transcripts: {key}")

    master = [
        {
            **relation_identity[(event_id, left_id, right_id)],
            "transcript_id_5prime": left_id,
            "transcript_id_3prime": right_id,
            "transcript_selection": TRANSCRIPT_SELECTION,
            "source_record_count": relation_counts[(event_id, left_id, right_id)],
        }
        for event_id, left_id, right_id in sorted(relation_counts)
    ]
    audit = []
    for key in sorted(audit_counts):
        source_id, event_id, source_transcript, resolved, selection = key
        failed_step, reason = audit_reason[key]
        audit.append(
            {
                "source_id": source_id,
                "event_id": event_id,
                "transcript_id_source": source_transcript,
                "transcript_id": resolved,
                "transcript_selection": selection,
                "failed_step": failed_step,
                "qc_reason": reason,
                "source_record_count": audit_counts[key],
            }
        )
    return master, audit
