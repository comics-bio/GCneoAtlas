# Biological logic | Gene fusions | S4 Reference and risk assessment
# For each HLA-I occurrence, apply the UniProt peptide and GENCODE transcript sequence checks,
# then screen survivors against GENCODE translations.
# Require complete search coverage before treating a query as unmatched.
# Different nucleotide encodings of one peptide retain separate evidence.

"""Build Fusion exact-match risk annotations and HLA-I membership."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

STAGE_ROOT = Path(__file__).resolve().parent


def _load_local(filename: str, module_name: str):
    if module_name in sys.modules:
        return sys.modules[module_name]
    source_root = STAGE_ROOT.parent
    if str(source_root) not in sys.path:
        sys.path.insert(0, str(source_root))
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Fusion S4 module for {filename}")
    return module


INPUT_DATA = _load_local("01_input_data.py", "s4_risk_annotation.01_input_data")

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
STAGE_ID = "S4"
AA_RISK_REFERENCE_ID = "UniProt_UP000005640_reviewed_bundle"
NT_RISK_REFERENCE_ID = "GENCODE_v49_transcriptome"
GENCODE_AA_REFERENCE_ID = "GENCODE_v49_ALL_translations"
# =============================================================================

OCCURRENCE_COLUMNS = INPUT_DATA.OCCURRENCE_COLUMNS
RISK_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_5prime",
    "transcript_id_3prime",
    "projection_model",
    "reading_frame",
    "orf_start_aa_1based",
    "orf_end_aa_1based",
    "junction_offset_nt_0based",
    "peptide_sequence",
    "peptide_start_aa_1based",
    "peptide_end_aa_1based",
    "risk_type",
    "risk_reference_id",
    "risk_status",
    "risk_reason",
    "exact_occurrence_count",
    "matched_reference_record_count",
)
MEMBERSHIP_COLUMNS = OCCURRENCE_COLUMNS + (
    "candidate_membership_status",
    "candidate_membership_reason",
)
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)


def audit_map(
    table,
    label: str,
    expected_query_type: str | None = None,
) -> dict[str, dict[str, object]]:
    """Validate one complete exact-match audit and index it by query."""
    records = table.to_dict("records")
    index: dict[str, dict[str, object]] = {}
    for row in records:
        query = str(row.get("query_sequence", "")).strip().upper()
        if not query or query in index:
            raise ValueError(f"Blank or duplicate {label} query_sequence: {query!r}")
        index[query] = row
    required = {"query_sequence", "n_exact_occurrences", "n_reference_records"}
    observed = set(records[0]) if records else set(getattr(table, "columns", ()))
    missing = sorted(required - observed)
    if missing:
        raise ValueError(f"{label} missing columns: {missing}")
    for query, row in index.items():
        if expected_query_type is not None:
            if str(row.get("query_type", "")).strip() != expected_query_type:
                raise ValueError(
                    f"Unexpected {label} query_type for {query}: {row.get('query_type', '')}"
                )
        try:
            occurrences = int(row["n_exact_occurrences"])
            reference_records = int(row["n_reference_records"])
        except (TypeError, ValueError) as error:
            raise ValueError(f"Non-integer {label} count for {query}") from error
        if occurrences < 0 or reference_records < 0 or reference_records > occurrences:
            raise ValueError(f"Invalid {label} counts for {query}")
    return index


def _require_complete_audit(
    observed: set[str],
    expected: set[str],
    label: str,
) -> None:
    missing = sorted(expected - observed)
    extra = sorted(observed - expected)
    if missing or extra:
        raise ValueError(f"Incomplete {label} coverage: missing={missing[:5]};extra={extra[:5]}")


def build_tables(
    occurrences: list[dict[str, str]],
    aa_audit,
    nt_audit,
    *,
    peptide_lengths: tuple[int, ...] | None = None,
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Build the unchanged three S4 tables with occurrence-specific NT risk."""
    hla_i = INPUT_DATA.validate_occurrences(occurrences, peptide_lengths=peptide_lengths)
    aa = audit_map(aa_audit, "amino-acid risk audit", "aa")
    nt = audit_map(nt_audit, "coding-nucleotide risk audit", "nt")
    expected_aa = {str(row["peptide_sequence"]).strip().upper() for row in hla_i}
    expected_nt = {str(row["mutant_peptide_coding_nt"]).strip().upper() for row in hla_i}
    _require_complete_audit(set(aa), expected_aa, "amino-acid risk audit")
    _require_complete_audit(set(nt), expected_nt, "coding-nucleotide risk audit")

    risk_rows: list[dict[str, object]] = []
    membership: list[dict[str, object]] = []
    for row in hla_i:
        peptide = str(row["peptide_sequence"]).strip().upper()
        coding_nt = str(row["mutant_peptide_coding_nt"]).strip().upper()
        aa_row = aa[peptide]
        nt_row = nt[coding_nt]
        aa_hits = int(aa_row["n_exact_occurrences"])
        aa_records = int(aa_row["n_reference_records"])
        nt_hits = int(nt_row["n_exact_occurrences"])
        nt_records = int(nt_row["n_reference_records"])
        common = {
            "source_id": SOURCE_ID,
            "event_id": row["event_id"],
            "transcript_id_5prime": row["transcript_id_5prime"],
            "transcript_id_3prime": row["transcript_id_3prime"],
            "projection_model": row["projection_model"],
            "reading_frame": row["reading_frame"],
            "orf_start_aa_1based": row["orf_start_aa_1based"],
            "orf_end_aa_1based": row["orf_end_aa_1based"],
            "junction_offset_nt_0based": row["junction_offset_nt_0based"],
            "peptide_sequence": row["peptide_sequence"],
            "peptide_start_aa_1based": row["peptide_start_aa_1based"],
            "peptide_end_aa_1based": row["peptide_end_aa_1based"],
        }
        risk_rows.extend(
            (
                {
                    **common,
                    "risk_type": "aa_exact_self_match",
                    "risk_reference_id": AA_RISK_REFERENCE_ID,
                    "risk_status": "flagged" if aa_hits else "pass",
                    "risk_reason": (
                        "exact_human_proteome_match_detected"
                        if aa_hits
                        else "no_exact_human_proteome_match_detected"
                    ),
                    "exact_occurrence_count": aa_hits,
                    "matched_reference_record_count": aa_records,
                },
                {
                    **common,
                    "risk_type": "coding_nt_exact_normal_transcript_match",
                    "risk_reference_id": NT_RISK_REFERENCE_ID,
                    "risk_status": "flagged" if nt_hits else "pass",
                    "risk_reason": (
                        "exact_normal_transcript_match_detected"
                        if nt_hits
                        else "no_exact_normal_transcript_match_detected"
                    ),
                    "exact_occurrence_count": nt_hits,
                    "matched_reference_record_count": nt_records,
                },
            )
        )
        if aa_hits:
            status, reason = "excluded", "high_aa_exact_self_match"
        elif nt_hits:
            status, reason = (
                "excluded",
                "moderate_nt_exact_normal_transcript_match",
            )
        else:
            status, reason = "included", "low_no_exact_match_detected"
        membership.append(
            {
                **{field: row[field] for field in OCCURRENCE_COLUMNS},
                "candidate_membership_status": status,
                "candidate_membership_reason": reason,
            }
        )

    full_occurrence_keys = {
        tuple(str(row[field]) for field in INPUT_DATA.OCCURRENCE_KEY_COLUMNS) for row in membership
    }
    # Retain the historical observed_value contract while using the complete
    # formal occurrence key above for the blocking status.
    historical_display_keys = {
        (
            row["event_id"],
            row["transcript_id_5prime"],
            row["transcript_id_3prime"],
            row["peptide_sequence"],
            row["peptide_start_aa_1based"],
        )
        for row in membership
    }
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
                "risk_annotation_two_references_per_occurrence",
                "pass" if len(risk_rows) == 2 * len(membership) else "fail",
                f"risk={len(risk_rows)};occurrences={len(membership)}",
                "AA and coding-NT exact-match evidence are separate rows",
            ),
            (
                "candidate_membership_partition_complete",
                "pass" if len(membership) == len(hla_i) else "fail",
                len(membership),
                "every HLA-I occurrence is retained or explicitly excluded",
            ),
            (
                "risk_expands_to_formal_occurrence",
                ("pass" if len(full_occurrence_keys) == len(membership) else "fail"),
                len(historical_display_keys),
                "risk is computed sequence-wise then expanded without losing context lineage",
            ),
        )
    ]
    return risk_rows, membership, qc


def apply_gencode_filter(risk_rows, membership, qc, gencode_audit, n_records):
    """Append GENCODE AA screening after both UniProt AA and GENCODE RNA gates."""
    reached = [r for r in membership if r["candidate_membership_status"] == "included"]
    matches = audit_map(gencode_audit, "GENCODE translation audit", "aa")
    _require_complete_audit(
        set(matches), {r["peptide_sequence"] for r in reached}, "GENCODE translation audit"
    )
    if reached and n_records <= 0:
        raise ValueError("GENCODE translation reference scan is empty")
    identity_fields = RISK_COLUMNS[: RISK_COLUMNS.index("risk_type")]
    for row in reached:
        match = matches[row["peptide_sequence"]]
        count = int(match["n_exact_occurrences"])
        risk_rows.append(
            {
                **{field: row[field] for field in identity_fields},
                "risk_type": "aa_exact_self_match",
                "risk_reference_id": GENCODE_AA_REFERENCE_ID,
                "risk_status": "flagged" if count else "pass",
                "risk_reason": "exact_gencode_translation_match"
                if count
                else "no_exact_gencode_translation_match",
                "exact_occurrence_count": count,
                "matched_reference_record_count": int(match["n_reference_records"]),
            }
        )
        if count:
            row["candidate_membership_status"] = "excluded"
            row["candidate_membership_reason"] = "exact_gencode_translation_match"
    coverage = next(
        r for r in qc if r["check_id"] == "risk_annotation_two_references_per_occurrence"
    )
    coverage.update(
        check_id="risk_annotation_reference_coverage",
        status="pass" if len(risk_rows) == 2 * len(membership) + len(reached) else "fail",
        observed_value=f"risk={len(risk_rows)};occurrences={len(membership)};GENCODE_reached={len(reached)}",
        detail="UniProt AA and GENCODE RNA evidence for every occurrence; GENCODE ALL AA evidence after both gates",
    )
    qc.append(
        dict(
            source_id=SOURCE_ID,
            stage_id=STAGE_ID,
            check_id="gencode_ALL_exact_AA_coverage",
            status="pass",
            observed_value=n_records,
            detail=f"ALL records; I/L distinct; queried_peptides={len(matches)}; no gene, biotype or expression exemption",
        )
    )
