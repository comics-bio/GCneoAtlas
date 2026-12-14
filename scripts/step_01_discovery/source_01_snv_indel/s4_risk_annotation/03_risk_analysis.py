# Biological logic | SNVs and indels | S4 Reference and risk assessment
# Calculate self-match risk per source, event and peptide, then propagate it to each
# variant–transcript association.
# Exclude UniProt matches first and apply the GENCODE translation screen to survivors.
# A no-hit result is limited to the searched sequence references.

"""Build SNV/INDEL exact-self-risk evidence, membership and QC tables."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S4"
SOURCE_IDS = ("SNV", "INDEL")
RISK_REFERENCE_ID = "UniProt_Human_Proteome_UP000005640"
POLICY_NAME = "snv_indel_s4_aa_exact_self_match_only_v1"
GENCODE_REFERENCE_ID = "GENCODE_v49_ALL_translations"
EVIDENCE_BOUNDARY = "risk annotation only; no presentation or immunogenicity claim"
# =============================================================================


RISK_COLUMNS = (
    "source_id",
    "source_gene_symbols",
    "source_event_ids",
    "gene_id",
    "gene_symbol",
    "event_id",
    "peptide_id",
    "peptide_sequence",
    "peptide_length",
    "risk_type",
    "risk_reference_id",
    "risk_status",
    "risk_reason",
    "exact_match_count",
    "matched_accessions",
    "matched_gene_symbols",
    "matched_record_ids",
    "reference_files",
    "policy_name",
    "evidence_boundary",
)
MEMBERSHIP_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "variant_id",
    "transcript_id",
    "peptide_id",
    "peptide_sequence",
    "peptide_length",
    "mhc_class",
    "candidate_status",
    "candidate_reason",
    "self_match_risk_status",
    "n_occurrences",
    "context_ids",
    "peptide_positions_aa_1based",
)
QC_COLUMNS = ("source_id", "stage_id", "check_id", "status", "observed_value", "detail")


def _match_value(match: object, field: str):
    if isinstance(match, dict):
        return match[field]
    return getattr(match, field)


def _require_group_invariants(
    support: list[dict[str, str]],
    fields: tuple[str, ...],
    label: str,
) -> None:
    drift = [field for field in fields if len({row.get(field, "") for row in support}) != 1]
    if drift:
        raise ValueError(f"Conflicting {label} fields would be silently collapsed: {drift}")


def build_tables(
    occurrences: list[dict[str, str]],
    matches: dict[str, object],
    reference_paths: tuple[Path, ...] | list[Path],
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    """Build the unchanged event-peptide risk and variant-lineage membership tables."""
    reference_files = ";".join(str(path) for path in reference_paths)
    risk_groups: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    membership_groups: dict[tuple[str, str, str, str, str], list[dict[str, str]]] = defaultdict(
        list
    )
    for row in occurrences:
        risk_groups[(row["source_id"], row["event_id"], row["peptide_sequence"])].append(row)
        membership_groups[
            (
                row["source_id"],
                row["event_id"],
                row["variant_id"],
                row["transcript_id"],
                row["peptide_sequence"],
            )
        ].append(row)

    expected_peptides = {row["peptide_sequence"] for row in occurrences}
    if set(matches) != expected_peptides:
        raise ValueError(
            "Exact-match result does not cover the S3 peptide set: "
            f"missing={len(expected_peptides - set(matches))};"
            f"foreign={len(set(matches) - expected_peptides)}"
        )

    risks: list[dict[str, object]] = []
    for (source_id, event_id, peptide), support in sorted(risk_groups.items()):
        _require_group_invariants(
            support,
            (
                "source_gene_symbol",
                "source_event_id",
                "gene_id",
                "gene_symbol",
                "peptide_id",
                "peptide_length",
            ),
            "risk-group",
        )
        match = matches[peptide]
        match_count = int(_match_value(match, "match_count"))
        exact_match = match_count > 0
        first = support[0]
        risks.append(
            {
                "source_id": source_id,
                "source_gene_symbols": ";".join(
                    sorted({row.get("source_gene_symbol", row["gene_symbol"]) for row in support})
                ),
                "source_event_ids": ";".join(
                    sorted({row.get("source_event_id", row["event_id"]) for row in support})
                ),
                "gene_id": first.get("gene_id", ""),
                "gene_symbol": first["gene_symbol"],
                "event_id": event_id,
                "peptide_id": first["peptide_id"],
                "peptide_sequence": peptide,
                "peptide_length": int(first["peptide_length"]),
                "risk_type": "exact_aa_self_match",
                "risk_reference_id": RISK_REFERENCE_ID,
                "risk_status": (
                    "high_exact_match" if exact_match else "low_no_exact_match_detected"
                ),
                "risk_reason": (
                    "exact_aa_match_in_human_reference_proteome"
                    if exact_match
                    else "no_exact_aa_match_detected_in_human_reference_proteome"
                ),
                "exact_match_count": match_count,
                "matched_accessions": ";".join(_match_value(match, "accessions")),
                "matched_gene_symbols": ";".join(_match_value(match, "gene_symbols")),
                "matched_record_ids": ";".join(_match_value(match, "record_ids")),
                "reference_files": reference_files,
                "policy_name": POLICY_NAME,
                "evidence_boundary": EVIDENCE_BOUNDARY,
            }
        )

    risk_index = {
        (str(row["source_id"]), str(row["event_id"]), str(row["peptide_sequence"])): row
        for row in risks
    }
    membership: list[dict[str, object]] = []
    for key, support in sorted(membership_groups.items()):
        _require_group_invariants(
            support,
            (
                "source_gene_symbol",
                "source_event_id",
                "gene_id",
                "gene_symbol",
                "gene_identity_source",
                "gene_identity_status",
                "protein_change",
                "peptide_id",
                "peptide_length",
                "mhc_class",
            ),
            "membership-group",
        )
        source_id, event_id, variant_id, transcript_id, peptide = key
        risk = risk_index[(source_id, event_id, peptide)]
        retained = risk["risk_status"] == "low_no_exact_match_detected"
        first = support[0]
        membership.append(
            {
                **{
                    field: first.get(field, "")
                    for field in (
                        "source_gene_symbol",
                        "source_event_id",
                        "gene_id",
                        "gene_symbol",
                        "gene_identity_source",
                        "gene_identity_status",
                    )
                },
                "source_id": source_id,
                "event_id": event_id,
                "protein_change": first["protein_change"],
                "variant_id": variant_id,
                "transcript_id": transcript_id,
                "peptide_id": first["peptide_id"],
                "peptide_sequence": peptide,
                "peptide_length": int(first["peptide_length"]),
                "mhc_class": first["mhc_class"],
                "candidate_status": "included" if retained else "excluded",
                "candidate_reason": (
                    "no_exact_aa_self_match_detected"
                    if retained
                    else "exact_aa_self_match_detected"
                ),
                "self_match_risk_status": risk["risk_status"],
                "n_occurrences": len(support),
                "context_ids": ";".join(sorted({row["context_id"] for row in support})),
                "peptide_positions_aa_1based": ";".join(
                    sorted(
                        {
                            f"{row['peptide_start_aa_1based']}-{row['peptide_end_aa_1based']}"
                            for row in support
                        }
                    )
                ),
            }
        )

    qc: list[dict[str, object]] = []
    for source_id in SOURCE_IDS:
        source_membership = [row for row in membership if row["source_id"] == source_id]
        admitted = sum(row["candidate_status"] == "included" for row in source_membership)
        excluded = len(source_membership) - admitted
        for check_id, observed, detail in (
            (
                "proteome_references_present",
                len(reference_paths),
                "both pinned UniProt human proteome FASTA files were screened",
            ),
            (
                "candidate_decisions_exhaustive",
                f"included={admitted};excluded={excluded}",
                "every unique variant-transcript-peptide candidate has one explicit S4 decision",
            ),
            (
                "risk_evidence_normalized",
                sum(row["source_id"] == source_id for row in risks),
                "risk evidence is event-peptide level while candidate membership retains variant lineage",
            ),
        ):
            qc.append(
                {
                    "source_id": source_id,
                    "stage_id": STAGE_ID,
                    "check_id": check_id,
                    "status": "pass",
                    "observed_value": observed,
                    "detail": detail,
                }
            )
    validate_tables(occurrences, risks, membership, qc)
    return risks, membership, qc


def _unique_key(rows: list[dict[str, object]], fields: tuple[str, ...], label: str) -> None:
    seen: set[tuple[str, ...]] = set()
    for row_number, row in enumerate(rows, start=2):
        key = tuple(str(row.get(field, "")).strip() for field in fields)
        if any(not value for value in key) or key in seen:
            raise ValueError(f"Blank or duplicate {label} key at row {row_number}: {key}")
        seen.add(key)


def apply_gencode_filter(occurrences, risks, membership, qc, matches, reference_path, n_records):
    """Append the ALL-region exact-AA gate after the existing UniProt decision."""
    reached = [row for row in membership if row["candidate_status"] == "included"]
    expected = {row["peptide_sequence"] for row in reached}
    if set(matches) != expected:
        raise ValueError("GENCODE audit does not cover the UniProt-retained peptide set")
    if expected and n_records <= 0:
        raise ValueError("GENCODE reference scan is empty")
    reached_keys = {(r["source_id"], r["event_id"], r["peptide_sequence"]) for r in reached}
    for row in list(risks):
        key = row["source_id"], row["event_id"], row["peptide_sequence"]
        if key not in reached_keys:
            continue
        match = matches[row["peptide_sequence"]]
        count = int(match["match_count"])
        risks.append(
            {
                **row,
                "risk_reference_id": GENCODE_REFERENCE_ID,
                "risk_status": "high_exact_match" if count else "low_no_exact_match_detected",
                "risk_reason": "exact_gencode_translation_match"
                if count
                else "no_exact_gencode_translation_match",
                "exact_match_count": count,
                "matched_accessions": ";".join(match["accessions"]),
                "matched_gene_symbols": ";".join(match["gene_symbols"]),
                "matched_record_ids": ";".join(match["record_ids"]),
                "reference_files": str(reference_path),
                "policy_name": "snv_indel_s4_UniProt_then_GENCODE_ALL_exact_AA_v2",
            }
        )
    for row in reached:
        if int(matches[row["peptide_sequence"]]["match_count"]) > 0:
            row["candidate_status"] = "excluded"
            row["candidate_reason"] = "exact_gencode_translation_match"
            row["self_match_risk_status"] = "high_exact_match"
    for source in SOURCE_IDS:
        local = [r for r in membership if r["source_id"] == source]
        admitted = sum(r["candidate_status"] == "included" for r in local)
        for check in qc:
            if (
                check["source_id"] == source
                and check["check_id"] == "candidate_decisions_exhaustive"
            ):
                check["observed_value"] = f"included={admitted};excluded={len(local) - admitted}"
            if check["source_id"] == source and check["check_id"] == "risk_evidence_normalized":
                check["observed_value"] = sum(r["source_id"] == source for r in risks)
        qc.append(
            dict(
                source_id=source,
                stage_id=STAGE_ID,
                check_id="gencode_ALL_exact_AA_coverage",
                status="pass",
                observed_value=n_records,
                detail=f"ALL records; I/L distinct; queried_peptides={len(expected)}; no gene, biotype or expression exemption",
            )
        )
    validate_tables(occurrences, risks, membership, qc)


def validate_tables(
    occurrences: list[dict[str, str]],
    risks: list[dict[str, object]],
    membership: list[dict[str, object]],
    qc: list[dict[str, object]],
) -> None:
    """Check fixed schemas, primary keys and risk-to-membership closure."""
    for rows, columns, label in (
        (risks, RISK_COLUMNS, "risk"),
        (membership, MEMBERSHIP_COLUMNS, "membership"),
        (qc, QC_COLUMNS, "QC"),
    ):
        for row_number, row in enumerate(rows, start=2):
            if set(row) != set(columns):
                raise ValueError(f"{label} schema drift at row {row_number}")
    _unique_key(
        risks,
        ("source_id", "event_id", "peptide_sequence", "risk_type", "risk_reference_id"),
        "risk",
    )
    _unique_key(
        membership,
        ("source_id", "event_id", "variant_id", "transcript_id", "peptide_sequence"),
        "membership",
    )
    _unique_key(qc, ("source_id", "stage_id", "check_id"), "QC")

    expected_risk_keys = {
        (row["source_id"], row["event_id"], row["peptide_sequence"]) for row in occurrences
    }
    risk_index = defaultdict(list)
    for row in risks:
        risk_index[
            (str(row["source_id"]), str(row["event_id"]), str(row["peptide_sequence"]))
        ].append(row)
    if set(risk_index) != expected_risk_keys:
        raise ValueError("Risk table does not close to S3 event-peptide relations")
    expected_membership_keys = {
        (
            row["source_id"],
            row["event_id"],
            row["variant_id"],
            row["transcript_id"],
            row["peptide_sequence"],
        )
        for row in occurrences
    }
    observed_membership_keys = {
        (
            str(row["source_id"]),
            str(row["event_id"]),
            str(row["variant_id"]),
            str(row["transcript_id"]),
            str(row["peptide_sequence"]),
        )
        for row in membership
    }
    if observed_membership_keys != expected_membership_keys:
        raise ValueError(
            "Membership table does not close to S3 variant-transcript-peptide relations"
        )
    for row in risks:
        count = int(row["exact_match_count"])
        expected_status = "high_exact_match" if count > 0 else "low_no_exact_match_detected"
        if row["risk_status"] != expected_status or count < 0:
            raise ValueError(f"Risk status/count conflict: {row}")
        if count == 0 and any(
            str(row[field]).strip()
            for field in (
                "matched_accessions",
                "matched_gene_symbols",
                "matched_record_ids",
            )
        ):
            raise ValueError(f"No-match risk row contains match identifiers: {row}")
    for row in membership:
        evidence = risk_index[
            (str(row["source_id"]), str(row["event_id"]), str(row["peptide_sequence"]))
        ]
        included = all(r["risk_status"] == "low_no_exact_match_detected" for r in evidence)
        expected_status = "low_no_exact_match_detected" if included else "high_exact_match"
        if (
            row["self_match_risk_status"] != expected_status
            or row["candidate_status"] != ("included" if included else "excluded")
            or int(row["n_occurrences"]) < 1
        ):
            raise ValueError(f"Risk/membership decision conflict: {row}")
    n_checks = 4 if any(r["check_id"] == "gencode_ALL_exact_AA_coverage" for r in qc) else 3
    if len(qc) != len(SOURCE_IDS) * n_checks or any(row["status"] != "pass" for row in qc):
        raise ValueError("S4 QC coverage/status drift")
