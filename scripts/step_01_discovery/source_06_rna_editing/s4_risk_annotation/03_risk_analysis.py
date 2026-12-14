# Biological logic | RNA editing | S4 Reference and risk assessment
# Exclude occurrences when their edited peptide already occurs in the full WT context
# or UniProt search.
# Apply the GENCODE translation filter to the remaining sequences.
# Preserve event-level risk evidence separately from individual transcript and
# position membership.

"""Build Editing WT-context and exact-human-proteome risk relations."""

from __future__ import annotations

import importlib
from collections import defaultdict
from pathlib import Path
from typing import Iterable, Mapping, Sequence

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
EVIDENCE_BOUNDARY = (
    "RNA-editing candidate with expression, self-risk and predicted HLA-binding "
    "evidence only; not antigen presentation, immunogenicity, or validation"
)
# =============================================================================

STAGE_ROOT = Path(__file__).resolve().parent
INPUT_DATA = importlib.import_module("source_06_rna_editing.s4_risk_annotation.01_input_data")
SCREEN = importlib.import_module("source_06_rna_editing.s4_risk_annotation.02_exact_match_screen")
if Path(INPUT_DATA.__file__).resolve() != (STAGE_ROOT / "01_input_data.py").resolve():
    raise ImportError("Loaded unexpected Editing S4 input-data module")
if Path(SCREEN.__file__).resolve() != (STAGE_ROOT / "02_exact_match_screen.py").resolve():
    raise ImportError("Loaded unexpected Editing S4 exact-match module")

RISK_COLUMNS = (
    "source_id",
    "event_id",
    "peptide_sequence",
    "risk_type",
    "risk_reference_id",
    "risk_status",
    "risk_score",
    "exact_occurrence_count",
    "risk_evidence",
    "evidence_boundary",
)
MEMBERSHIP_COLUMNS = INPUT_DATA.OCCURRENCE_COLUMNS + (
    "candidate_membership_status",
    "candidate_membership_reason",
    "normal_risk_status",
    "normal_risk_reference",
    "normal_risk_evidence",
    "evidence_boundary",
)

exact_self_matches = SCREEN.exact_self_matches
index_exact_self_matches = SCREEN.index_exact_self_matches


def build_risk_tables(
    occurrences: Sequence[Mapping[str, object]],
    proteome_sequences: Iterable[str],
    *,
    cores: int = 1,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Build risk evidence and one gate result per event-transcript-peptide."""
    if not occurrences:
        return [], []
    proteome = tuple(proteome_sequences)
    self_match_index = index_exact_self_matches(
        (str(row.get("peptide_sequence") or "") for row in occurrences),
        proteome,
        cores=cores,
    )
    risk: list[dict[str, object]] = []
    membership: list[dict[str, object]] = []
    membership_seen: dict[tuple[str, str, str], tuple[bool, int, int, tuple[str, ...]]] = {}
    wt_by_event_peptide: dict[tuple[str, str], set[bool]] = defaultdict(set)
    for row in occurrences:
        event = str(row.get("event_id") or "")
        peptide = str(row.get("peptide_sequence") or "").upper()
        wt_by_event_peptide[event, peptide].add(
            int(str(row.get("wt_full_length_occurrence_count") or "0")) > 0
        )
    risk_seen: set[tuple[str, str]] = set()
    for row in occurrences:
        source_id = str(row.get("source_id") or SOURCE_ID)
        event_id = str(row.get("event_id") or "")
        transcript_id = str(row.get("transcript_id") or "")
        peptide = str(row.get("peptide_sequence") or "").upper()
        key = (event_id, transcript_id, peptide)
        if not all(key):
            raise ValueError(f"Blank editing risk occurrence key: {key}")
        n_matches, n_occurrences, accessions = self_match_index[peptide]
        wt_match = int(str(row.get("wt_full_length_occurrence_count") or "0")) > 0
        evidence = (wt_match, n_matches, n_occurrences, accessions)
        if key in membership_seen:
            if membership_seen[key] != evidence:
                raise ValueError(f"Conflicting self-risk for repeated Editing occurrence: {key}")
            continue
        membership_seen[key] = evidence

        decision = "excluded" if wt_match or n_matches else "included"
        risk_key = (event_id, peptide)
        if risk_key not in risk_seen:
            risk_seen.add(risk_key)
            wt_states = wt_by_event_peptide[risk_key]
            event_wt_match = True in wt_states
            wt_evidence = ""
            if wt_states == {True}:
                wt_evidence = "mutant_peptide_occurs_in_same_reconstruction_WT_protein"
            elif event_wt_match:
                wt_evidence = "mutant_peptide_occurs_in_some_reconstruction_WT_proteins"
            risk.extend(
                (
                    {
                        "source_id": source_id,
                        "event_id": event_id,
                        "peptide_sequence": peptide,
                        "risk_type": "exact_wt_context_self_match",
                        "risk_reference_id": "Editing_same_reconstruction_WT_protein",
                        "risk_status": (
                            "risk_detected" if event_wt_match else "no_exact_self_match"
                        ),
                        "risk_score": int(event_wt_match),
                        "exact_occurrence_count": int(event_wt_match),
                        "risk_evidence": wt_evidence,
                        "evidence_boundary": EVIDENCE_BOUNDARY,
                    },
                    {
                        "source_id": source_id,
                        "event_id": event_id,
                        "peptide_sequence": peptide,
                        "risk_type": "exact_human_proteome_self_match",
                        "risk_reference_id": "UniProtKB_reviewed_human_plus_isoforms",
                        "risk_status": ("risk_detected" if n_matches else "no_exact_self_match"),
                        "risk_score": n_matches,
                        "exact_occurrence_count": n_occurrences,
                        "risk_evidence": ";".join(accessions),
                        "evidence_boundary": EVIDENCE_BOUNDARY,
                    },
                )
            )
        if wt_match and n_matches:
            normal_risk_status = "exact_wt_and_proteome_match"
            membership_reason = "exact_wt_and_uniprot_match"
        elif wt_match:
            normal_risk_status = "exact_wt_context_match"
            membership_reason = "exact_wt_context_match"
        elif n_matches:
            normal_risk_status = "exact_proteome_match"
            membership_reason = "exact_uniprot_match"
        else:
            normal_risk_status = "no_exact_self_match"
            membership_reason = "no_exact_self_match"
        membership.append(
            {
                **dict(row),
                "source_id": source_id,
                "candidate_membership_status": decision,
                "candidate_membership_reason": membership_reason,
                "normal_risk_status": normal_risk_status,
                "normal_risk_reference": (
                    "Editing_same_reconstruction_WT_protein;UniProtKB_reviewed_human_plus_isoforms"
                ),
                "normal_risk_evidence": (
                    f"exact_wt_context={str(wt_match).lower()};"
                    f"uniprot_protein_count={n_matches};"
                    f"uniprot_occurrence_count={n_occurrences};"
                    f"uniprot_accessions={';'.join(accessions)}"
                ),
                "evidence_boundary": EVIDENCE_BOUNDARY,
            }
        )
    return risk, membership


def apply_gencode_filter(risk, membership, matches):
    """Append reference-translation evidence after paired-WT and UniProt gates."""
    reached = [r for r in membership if r["candidate_membership_status"] == "included"]
    if set(matches) != {r["peptide_sequence"] for r in reached}:
        raise ValueError("GENCODE audit does not cover the WT/UniProt-retained peptides")
    recorded = set()
    for row in reached:
        peptide = row["peptide_sequence"]
        count, positions, accessions = matches[peptide]
        key = row["source_id"], row["event_id"], peptide
        if key not in recorded:
            recorded.add(key)
            risk.append(
                dict(
                    source_id=row["source_id"],
                    event_id=row["event_id"],
                    peptide_sequence=peptide,
                    risk_type="exact_gencode_translation_match",
                    risk_reference_id="GENCODE_v49_ALL_translations",
                    risk_status="risk_detected" if count else "no_exact_self_match",
                    risk_score=count,
                    exact_occurrence_count=positions,
                    risk_evidence=";".join(accessions),
                    evidence_boundary=EVIDENCE_BOUNDARY,
                )
            )
        row["normal_risk_reference"] += ";GENCODE_v49_ALL_translations"
        row["normal_risk_evidence"] += (
            f";gencode_reference_count={count};gencode_occurrence_count={positions};gencode_accessions={';'.join(accessions)}"
        )
        if count:
            row["candidate_membership_status"] = "excluded"
            row["candidate_membership_reason"] = "exact_gencode_translation_match"
            row["normal_risk_status"] = "exact_gencode_translation_match"
