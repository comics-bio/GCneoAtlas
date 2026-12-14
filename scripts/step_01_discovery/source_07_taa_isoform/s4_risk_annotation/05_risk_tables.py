# Biological logic | Tumor-associated isoforms | S4 Reference and risk assessment
# Combine occurrence-level source eligibility, GTEx status and GENCODE carrier sets.
# Exclude a peptide shared with a noncandidate same-gene transcript or any other reference gene.
# Keep the UniProt annotations and the specific exclusion reason when aggregating membership.

"""Assemble TAA risk annotations, candidate membership, and blocking QC."""

from __future__ import annotations

from collections import defaultdict
from typing import Mapping, Sequence

RISK_COLUMNS = (
    "source_id",
    "event_id",
    "peptide_sequence",
    "risk_type",
    "risk_reference_id",
    "risk_annotation_result",
    "risk_annotation_evidence",
    "evidence_boundary",
)

CANDIDATE_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "transcript_symbol",
    "gene_id",
    "gene_symbol",
    "peptide_sequence",
    "peptide_length",
    "peptide_coding_nt",
    "isoform_specificity_status",
    "matched_comparator_transcript_ids",
    "other_gene_exact_match_risk",
    "uniprot_risk_unknown",
    "gtex_transcript_id",
    "gtex_join_status",
    "gtex_safety_class",
    "n_positive",
    "n_evaluable",
    "frequency",
    "candidate_membership_status",
    "candidate_membership_reason",
    "evidence_boundary",
)

QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "qc_status",
    "observed",
    "expected",
)


def peptide_source_genes(
    occurrences: Sequence[Mapping[str, object]],
) -> dict[str, set[str]]:
    genes: dict[str, set[str]] = defaultdict(set)
    for row in occurrences:
        genes[str(row["peptide_sequence"])].add(str(row["gene_symbol"]))
    return dict(genes)


def aggregate_membership_status(statuses: set[str], coding_nt: set[str]) -> tuple[str, bool]:
    """Resolve membership while preserving an established biological exclusion."""
    membership_status = (
        "included"
        if statuses == {"included"}
        else "manual_review"
        if "hold" in statuses
        else "excluded"
    )
    ambiguous_coding_nt = len(coding_nt) != 1
    if membership_status == "included" and ambiguous_coding_nt:
        membership_status = "manual_review"
    return membership_status, ambiguous_coding_nt


def _require_equal_relation_fields(
    first: Mapping[str, object], current: Mapping[str, object]
) -> None:
    fields = (
        "transcript_symbol",
        "gene_id",
        "gene_symbol",
        "peptide_length",
        "isoform_specificity_status",
        "matched_comparator_transcript_ids",
        "other_gene_exact_match_risk",
        "uniprot_risk_unknown",
        "gtex_transcript_id",
        "gtex_join_status",
        "gtex_safety_class",
        "n_positive",
        "n_evaluable",
        "frequency",
        "candidate_membership_status",
        "candidate_membership_reason",
    )
    mismatches = [field for field in fields if first[field] != current[field]]
    if mismatches:
        raise ValueError(
            f"TAA peptide relation has conflicting annotation across occurrences: {mismatches}"
        )


def build_risk_tables(
    membership_rows: Sequence[Mapping[str, object]],
    occurrences: Sequence[Mapping[str, object]],
    candidates_by_gene: Mapping[str, set[str]],
    reference_carriers,
    reference_transcripts,
    proteome: Mapping[str, Mapping[str, object]],
    isoform_specificity,
    *,
    expected_occurrences: int,
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    dict[str, int],
]:
    """Apply source lineage, GENCODE specificity gates and supplementary UniProt annotation."""
    membership: dict[str, Mapping[str, object]] = {}
    for row in membership_rows:
        event_id = str(row["event_id"])
        if event_id in membership:
            raise ValueError(f"Duplicate S0 membership event in S4: {event_id}")
        membership[event_id] = row

    relation_index: dict[tuple[str, str, str], dict[str, object]] = {}
    risk_index: dict[tuple[str, str, str, str, str], dict[str, object]] = {}
    for occurrence in occurrences:
        event_id = str(occurrence["event_id"])
        peptide = str(occurrence["peptide_sequence"])
        s0_row = membership.get(event_id)
        if s0_row is None:
            raise ValueError(f"TAA S4 orphan event absent from S0 membership: {event_id}")
        uniprot = proteome.get(peptide)
        if uniprot is None:
            raise ValueError(f"TAA peptide absent from UniProt scan result: {peptide}")
        specificity = isoform_specificity(
            occurrence,
            candidates_by_gene.get(str(occurrence["gene_id"]), set()),
            reference_carriers,
            reference_transcripts,
        )
        status = str(specificity["isoform_specificity_status"])
        if str(s0_row["frequency_gate_status"]) != "included":
            status = "excluded"
            reason = "s0_expression_or_gtex_membership_excluded"
        else:
            reason = str(specificity["isoform_specificity_reason"])
            if specificity["other_gene_exact_match_risk"]:
                status = "excluded"
                reason = (
                    reason + ";shared_with_other_gene_reference_translation"
                    if specificity["isoform_specificity_status"] == "excluded"
                    else "shared_with_other_gene_reference_translation"
                )
        relation = {
            **occurrence,
            **uniprot,
            **specificity,
            "gtex_transcript_id": s0_row["gtex_transcript_id"],
            "gtex_join_status": s0_row["gtex_join_status"],
            "gtex_safety_class": s0_row["gtex_safety_class"],
            "n_positive": s0_row["n_positive"],
            "n_evaluable": s0_row["n_evaluable"],
            "frequency": s0_row["frequency"],
            "candidate_membership_status": status,
            "candidate_membership_reason": reason,
            "evidence_boundary": (
                "non_mutant_taa_isoform_specificity_self_and_normal_risk_annotation"
            ),
        }
        relation_key = (event_id, str(occurrence["transcript_id"]), peptide)
        aggregate = relation_index.get(relation_key)
        if aggregate is None:
            relation_index[relation_key] = {
                "first": relation,
                "statuses": {status},
                "reasons": {reason},
                "coding_nt": {str(occurrence["peptide_coding_nt"])},
                "n_occurrences": 1,
            }
        else:
            _require_equal_relation_fields(aggregate["first"], relation)
            aggregate["statuses"].add(status)
            aggregate["reasons"].add(reason)
            aggregate["coding_nt"].add(str(occurrence["peptide_coding_nt"]))
            aggregate["n_occurrences"] += 1

        risks = (
            (
                "same_gene_isoform_self",
                "GENCODE_v49_pc_translations_all_biotypes",
                specificity["isoform_specificity_status"],
                specificity["isoform_specificity_reason"],
            ),
            (
                "normal_tissue_expression",
                "GTEx_V11_GENCODE_v47",
                s0_row["gtex_safety_class"],
                s0_row["gtex_join_status"],
            ),
            (
                "other_gene_reference_translation",
                "GENCODE_v49_pc_translations_all_genes",
                str(specificity["other_gene_exact_match_risk"]),
                specificity["matched_other_gene_ids"],
            ),
            (
                "human_proteome_exact_match",
                "UniProt_UP000005640_9606",
                str(uniprot["other_gene_exact_match_risk"]),
                str(uniprot["other_gene_exact_match_accessions"]),
            ),
        )
        for risk_type, reference, result, evidence in risks:
            risk_key = ("TAA", event_id, peptide, risk_type, reference)
            risk_row = {
                "source_id": "TAA",
                "event_id": event_id,
                "peptide_sequence": peptide,
                "risk_type": risk_type,
                "risk_reference_id": reference,
                "risk_annotation_result": result,
                "risk_annotation_evidence": evidence,
                "evidence_boundary": ("risk_annotation_not_presentation_or_immunogenicity"),
            }
            previous = risk_index.setdefault(risk_key, risk_row)
            if previous != risk_row:
                raise ValueError(f"Conflicting evidence for S4 risk key: {risk_key}")

    candidate_rows: list[dict[str, object]] = []
    for key, aggregate in sorted(relation_index.items()):
        statuses = set(aggregate["statuses"])
        reasons = set(aggregate["reasons"])
        coding_nt = set(aggregate["coding_nt"])
        first = aggregate["first"]
        membership_status, ambiguous_coding_nt = aggregate_membership_status(statuses, coding_nt)
        if ambiguous_coding_nt:
            reasons.add("multiple_synonymous_coding_nt_at_peptide_level")
        candidate_rows.append(
            {
                "source_id": "TAA",
                "event_id": key[0],
                "transcript_id": key[1],
                "transcript_symbol": first["transcript_symbol"],
                "gene_id": first["gene_id"],
                "gene_symbol": first["gene_symbol"],
                "peptide_sequence": key[2],
                "peptide_length": first["peptide_length"],
                "peptide_coding_nt": (next(iter(coding_nt)) if len(coding_nt) == 1 else ""),
                "isoform_specificity_status": first["isoform_specificity_status"],
                "matched_comparator_transcript_ids": first["matched_comparator_transcript_ids"],
                "other_gene_exact_match_risk": first["other_gene_exact_match_risk"],
                "uniprot_risk_unknown": first["uniprot_risk_unknown"],
                "gtex_transcript_id": first["gtex_transcript_id"],
                "gtex_join_status": first["gtex_join_status"],
                "gtex_safety_class": first["gtex_safety_class"],
                "n_positive": first["n_positive"],
                "n_evaluable": first["n_evaluable"],
                "frequency": first["frequency"],
                "candidate_membership_status": membership_status,
                "candidate_membership_reason": ";".join(sorted(reasons)),
                "evidence_boundary": ("non_mutant_taa_isoform_candidate_after_risk_annotation"),
            }
        )
    if not candidate_rows:
        raise ValueError("TAA S4 produced no candidate membership rows")

    risk_rows = list(risk_index.values())
    candidate_event_peptides = {
        (row["event_id"], row["peptide_sequence"]) for row in candidate_rows
    }
    risk_event_peptides = {(row["event_id"], row["peptide_sequence"]) for row in risk_rows}
    reconstructed_occurrences = sum(
        int(aggregate["n_occurrences"]) for aggregate in relation_index.values()
    )
    if (
        reconstructed_occurrences != len(occurrences)
        or reconstructed_occurrences != expected_occurrences
        or len(candidate_rows) != len(candidate_event_peptides)
        or risk_event_peptides != candidate_event_peptides
        or len(risk_rows) != 4 * len(candidate_event_peptides)
    ):
        raise ValueError("TAA S4 occurrence, candidate, and four-risk closure failed")

    qc = [
        {
            "source_id": "TAA",
            "stage_id": "S4",
            "check_id": "occurrence_partition",
            "qc_status": "pass",
            "observed": len(occurrences),
            "expected": expected_occurrences,
        },
        {
            "source_id": "TAA",
            "stage_id": "S4",
            "check_id": "non_mutant_evidence_boundary",
            "qc_status": "pass",
            "observed": sum(
                "mutation" in str(row["evidence_boundary"]).lower() for row in candidate_rows
            ),
            "expected": 0,
        },
    ]
    missing_gene_peptides = sum(
        bool(row.get("missing_gene_annotation_accessions")) for row in proteome.values()
    )
    audit = {
        "n_candidate_relations": len(candidate_rows),
        "n_risk_rows": len(risk_rows),
        "n_uniprot_missing_gene_annotation_peptides": missing_gene_peptides,
    }
    return risk_rows, candidate_rows, qc, audit
