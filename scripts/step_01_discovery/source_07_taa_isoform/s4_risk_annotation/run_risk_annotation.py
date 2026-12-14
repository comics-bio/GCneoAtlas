#!/usr/bin/env python3
# Biological logic | Tumor-associated isoforms | S4 Reference and risk assessment
# Compare source peptides against all records in the GENCODE v49 translation reference, including
# NMD-annotated isoforms.
# Require same-gene carriers to be confined to the admitted ENST set and exclude any
# cross-gene hit.
# Preserve S0 eligibility and retain UniProt evidence as annotation.

"""Annotate TAA isoform specificity, GTEx lineage, and human self-match risk."""

from __future__ import annotations
import importlib.util
import csv
import gzip
import json
import os
import sys
import time
from pathlib import Path
from datetime import datetime, timezone


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "TAA_S4_risk_annotation"
SAME_GENE_REFERENCE = "GENCODE_v49_pc_translations_all_biotypes"
GENCODE_PROTEIN_FASTA_DEFAULT = (
    "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.pc_translations.fa"
)
GENCODE_PROTEIN_FASTA_ENV = "TAA_GENCODE_PROTEIN_FASTA"
SPECIFICITY_RULE_VERSION = "gencode_all_translations_candidate_set_v1"
GTEX_REFERENCE = "GTEx_V11_GENCODE_v47"
UNIPROT_REFERENCE_ID = "UniProt_UP000005640_9606"
CANDIDATE_TYPE = "non_mutant_taa_isoform"
# =============================================================================


STAGE_CODE_ROOT = Path(__file__).resolve().parent


def _load_local(filename: str, module_name: str):
    path = STAGE_CODE_ROOT / filename
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load TAA S4 component: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


_io = _load_local("01_stage_io.py", "taa_s4_stage_io")
_admission = _load_local("02_input_admission.py", "taa_s4_input_admission")
_isoform = _load_local("03_isoform_specificity.py", "taa_s4_isoform_specificity")
_uniprot = _load_local("04_uniprot_exact_match.py", "taa_s4_uniprot_exact_match")
_tables = _load_local("05_risk_tables.py", "taa_s4_risk_tables")
_stage_output = _load_local("06_stage_output.py", "taa_s4_stage_output")

PROJECT_ROOT = STAGE_CODE_ROOT.parents[3]

# Stable direct-call names retained for scientific fixtures and maintenance.
isoform_specificity = _isoform.isoform_specificity
candidate_transcript_sets = _isoform.candidate_transcript_sets
reference_translation_carriers = _isoform.reference_translation_carriers
aggregate_membership_status = _tables.aggregate_membership_status


def main() -> int:
    """Validate source lineage and filter using all GENCODE translations."""
    mainline = _io.mainline_root(PROJECT_ROOT)
    outputs = _io.output_paths(PROJECT_ROOT)
    stage_root = outputs["risk_annotation"].parent
    with _stage_output.stage_run(stage_root, STAGE_ID) as state:
        return _run_stage(mainline, stage_root, outputs, state)


def _run_stage(
    mainline: Path,
    stage_root: Path,
    outputs: dict[str, Path],
    state: dict[str, object],
) -> int:
    input_paths = {
        item["artifact_id"]: mainline / "02_output" / item["directory"] / item["filename"]
        for item in _admission.STAGE_INPUTS
    }
    membership_rows = _io.read_tsv(input_paths["membership"])
    event_transcript_rows = _io.read_tsv(input_paths["event_transcript_master"])
    context_rows = _io.read_tsv(input_paths["sequence_context_master"])
    occurrences = _io.read_tsv(input_paths["peptide_occurrence"])
    input_tables = {
        "membership": membership_rows,
        "event_transcript_master": event_transcript_rows,
        "sequence_context_master": context_rows,
        "peptide_occurrence": occurrences,
    }
    for specification in _admission.STAGE_INPUTS:
        artifact_id = specification["artifact_id"]
        rows = input_tables[artifact_id]
        _admission.validate_exact_columns(
            artifact_id, rows, _admission.EXPECTED_COLUMNS[artifact_id]
        )

    lineage = _admission.validate_biological_lineage(
        membership_rows, event_transcript_rows, context_rows, occurrences
    )
    candidates_by_gene = _isoform.candidate_transcript_sets(membership_rows)
    protein_fasta = Path(os.environ.get(GENCODE_PROTEIN_FASTA_ENV, GENCODE_PROTEIN_FASTA_DEFAULT))
    reference_carriers, references = _isoform.reference_translation_carriers(
        (row["peptide_sequence"] for row in occurrences), protein_fasta, context_rows
    )
    for gene_id, transcript_ids in candidates_by_gene.items():
        if any(
            transcript_id not in references or references[transcript_id]["gene_id"] != gene_id
            for transcript_id in transcript_ids
        ):
            raise ValueError(
                "Source candidate transcript set does not match GENCODE reference identities"
            )

    # Biotype is annotation only: no protein translation is omitted by biotype,
    # partial-CDS status, missing primary-assembly annotation or expression.
    for reference in references.values():
        reference["transcript_type"] = "not_in_primary_annotation_registry"
        reference["admitted_candidate_transcript"] = reference[
            "transcript_id"
        ] in candidates_by_gene.get(reference["gene_id"], set())
    registry_path = mainline / "01_input/gencode_v49_transcript_registry.tsv"
    with registry_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            transcript_id = row["transcript_id_versioned"]
            if transcript_id in references:
                if row["gene_id"] != references[transcript_id]["gene_id"]:
                    raise ValueError("GENCODE annotation/FASTA gene identity mismatch")
                references[transcript_id]["transcript_type"] = row["protein_coding_status"]

    uniprot_reference = Path(
        os.environ.get(
            "TAA_UNIPROT_REFERENCE",
            "/opt/gcneo/data/refdata/Uniprot/UP000005640_9606.fasta",
        )
    )
    uniprot_isoforms = Path(
        os.environ.get(
            "TAA_UNIPROT_ISOFORMS",
            "/opt/gcneo/data/refdata/Uniprot/UP000005640_9606_additional.fasta.gz",
        )
    )
    peptide_genes = _tables.peptide_source_genes(occurrences)
    proteome = _uniprot.exact_proteome_matches(peptide_genes, (uniprot_reference, uniprot_isoforms))
    risk_rows, candidate_rows, qc, audit = _tables.build_risk_tables(
        membership_rows,
        occurrences,
        candidates_by_gene,
        reference_carriers,
        references,
        proteome,
        _isoform.isoform_specificity,
        expected_occurrences=lineage["n_expected_occurrences"],
    )
    if any(row["qc_status"] != "pass" for row in qc):
        raise ValueError(f"TAA S4 blocking QC failed: {qc}")

    output_tables = (
        (
            "risk_annotation",
            "risk_annotation",
            risk_rows,
            _tables.RISK_COLUMNS,
        ),
        (
            "candidate_membership",
            "s4_candidate_membership",
            candidate_rows,
            _tables.CANDIDATE_COLUMNS,
        ),
        ("s4_qc", "s4_qc", qc, _tables.QC_COLUMNS),
    )
    for artifact_id, contract_id, rows, columns in output_tables:
        _io.write_tsv_atomic(outputs[artifact_id], rows, columns)

    # Normalized reference evidence keeps candidate-group sharing and every
    # non-candidate/other-gene carrier traceable without inflating event counts.
    catalogue_rows = list(references.values())
    _io.write_tsv_atomic(outputs["reference_catalogue"], catalogue_rows, tuple(catalogue_rows[0]))
    with gzip.open(outputs["reference_matches"], "wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "peptide_sequence",
                "reference_transcript_id",
                "reference_protein_id",
                "reference_gene_id",
                "reference_gene_symbol",
                "reference_transcript_type",
            ]
        )
        for peptide, transcript_ids in sorted(reference_carriers.items()):
            for transcript_id in sorted(transcript_ids):
                reference = references[transcript_id]
                writer.writerow(
                    [
                        peptide,
                        transcript_id,
                        reference["protein_id"],
                        reference["gene_id"],
                        reference["gene_symbol"],
                        reference["transcript_type"],
                    ]
                )
    candidate_set_rows = [
        {
            "gene_id": gene_id,
            "gene_symbol": references[transcript_id]["gene_symbol"],
            "transcript_id": transcript_id,
            "transcript_symbol": references[transcript_id]["transcript_symbol"],
            "candidate_set_definition": "source_admitted_before_sequence_and_peptide_filtering",
        }
        for gene_id, transcript_ids in sorted(candidates_by_gene.items())
        for transcript_id in sorted(transcript_ids)
    ]
    _io.write_tsv_atomic(
        outputs["candidate_sets"], candidate_set_rows, tuple(candidate_set_rows[0])
    )
    same_gene_pass = [
        row for row in candidate_rows if row["isoform_specificity_status"] == "included"
    ]
    cross_gene_pass = [row for row in same_gene_pass if not row["other_gene_exact_match_risk"]]
    final_pass = [row for row in candidate_rows if row["candidate_membership_status"] == "included"]
    funnel = []
    for label, rows in [
        ("peptide_generating", candidate_rows),
        ("same_gene_candidate_set_specific", same_gene_pass),
        ("other_gene_matches_removed", cross_gene_pass),
        ("coding_nt_resolved_safety", final_pass),
    ]:
        funnel.append(
            {
                "stage": label,
                "n_events": len({row["event_id"] for row in rows}),
                "n_unique_peptides": len({row["peptide_sequence"] for row in rows}),
                "n_event_peptide_relations": len(rows),
                "n_genes": len({row["gene_id"] for row in rows}),
                "n_source_transcripts": len({row["transcript_id"] for row in rows}),
            }
        )
    _io.write_tsv_atomic(outputs["filter_counts"], funnel, tuple(funnel[0]))

    included = sum(row["candidate_membership_status"] == "included" for row in candidate_rows)
    excluded = sum(row["candidate_membership_status"] == "excluded" for row in candidate_rows)
    manual_review = sum(
        row["candidate_membership_status"] == "manual_review" for row in candidate_rows
    )
    counts = {
        "n_input": len(candidate_rows),
        "n_pass": included,
        "n_fail": excluded + manual_review,
        "n_unique_events": len({row["event_id"] for row in candidate_rows}),
        "n_unique_contexts": len(
            {(row["event_id"], row["transcript_id"]) for row in candidate_rows}
        ),
        "n_unique_peptides": len({row["peptide_sequence"] for row in candidate_rows}),
    }
    parameters = {
        "specificity_rule_version": SPECIFICITY_RULE_VERSION,
        "candidate_set": "source-admitted transcripts per gene, fixed before S4",
        "same_gene_rule": "all same-gene peptide carriers must belong to the admitted candidate transcript set",
        "cross_gene_rule": "exclude any exact match in any other reference gene, including other candidate genes",
        "reference_scope": "every record in gencode.v49.pc_translations.fa; all biotypes, including NMD",
        "partial_CDS_comparators": "use available reference translation; no gene-wide completeness hold",
        "NMD_expression_exception": False,
        "gtex_policy": "preserve_source_admission",
        "other_gene_exact_match_risk_reference": SAME_GENE_REFERENCE,
        "uniprot_policy": "supplementary_annotation_only",
    }
    metadata = {
        "run_id": state["run_id"],
        "stage_id": STAGE_ID,
        "status": "complete",
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": time.time() - float(state["started_at_epoch"]),
        "parameters": parameters,
        "counts": counts,
        "filter_counts": funnel,
        "n_reference_translations": len(references),
        "n_reference_NMD_translations": sum(
            row["transcript_type"] == "nonsense_mediated_decay" for row in references.values()
        ),
        "n_candidate_transcript_sets": len(candidates_by_gene),
        "n_admitted_candidate_transcripts": len(candidate_set_rows),
        "n_reference_peptide_transcript_matches": sum(map(len, reference_carriers.values())),
        "inputs": {
            key: str(value)
            for key, value in {
                "s0_event_membership": input_paths["membership"],
                "s1_event_transcript_master": input_paths["event_transcript_master"],
                "s2_sequence_context_master": input_paths["sequence_context_master"],
                "s3_peptide_occurrence": input_paths["peptide_occurrence"],
                "gencode_protein_fasta": protein_fasta,
                "gencode_transcript_annotation": registry_path,
                "uniprot_reference": uniprot_reference,
                "uniprot_additional_isoforms": uniprot_isoforms,
            }.items()
        },
        "outputs": {key: str(value) for key, value in outputs.items()},
        "biological_lineage": lineage,
        "risk_audit": audit,
    }
    (stage_root / "run_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    state["manager"].complete(
        {
            "blocking_qc_status": "pass",
            "counts": counts,
            "specificity_rule_version": SPECIFICITY_RULE_VERSION,
            "metadata_file": "run_metadata.json",
        }
    )
    print(
        f"TAA S4 complete: occurrences={len(occurrences)} "
        f"candidates={len(candidate_rows)} included={included} "
        f"excluded={excluded} manual_review={manual_review}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
