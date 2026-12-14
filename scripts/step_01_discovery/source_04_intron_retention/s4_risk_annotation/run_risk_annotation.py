#!/usr/bin/env python3
# Biological logic | Retained introns | S4 Reference and risk assessment
# Screen canonical and additional UniProt sequences and reconcile exact matches with the retained
# locus before applying isoform admission.
# GENCODE assists origin mapping.
# Keep the event–transcript–peptide evidence through both filters and collapse exact
# sequences only for prediction.

"""RI S4: ordered exact-AA self-risk annotation for HLA-I peptides."""

from __future__ import annotations

from pathlib import Path
import json
import os
import sys
import time
from datetime import datetime, timezone
from importlib import import_module
import pandas as pd


# ======================== PARAMETERS ========================
STAGE_ID = "S4"
SOURCE_ID = "RI"
S2_ROOT_REL = Path("02_publication_mainline/03b_RI/02_sequence_context")
S3_ROOT_REL = Path("02_publication_mainline/03b_RI/03_peptide")
OUTPUT_ROOT_REL = Path("02_publication_mainline/03b_RI/04_risk_annotation")
CANONICAL_REFERENCE_ID = "uniprot_canonical_human"
ADDITIONAL_REFERENCE_ID = "uniprot_additional_human_isoforms"
ORIGIN_TRANSLATION_REFERENCE_ID = "gencode_v49_protein_coding_translation"
CANONICAL_REFERENCE_ENV = "SPLICING_UNIPROT_CANONICAL"
ADDITIONAL_REFERENCE_ENV = "SPLICING_UNIPROT_ADDITIONAL_ISOFORMS"
ORIGIN_TRANSLATION_REFERENCE_ENV = "SPLICING_GENCODE_TRANSLATION"
BRANCH_OUTPUT_ROOT_ENV = "RI_PIPELINE_OUTPUT_ROOT"
# ============================================================


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[3]
sys.path.insert(1, str(PROJECT_ROOT))
LOCAL_MODULE_NAMES = (
    "01_io",
    "02_admission",
    "03_exact_match",
    "04_tables",
    "05_contracts",
    "06_runtime",
    "07_isoform_admission",
    "08_reference_origin",
)
for module_name in LOCAL_MODULE_NAMES:
    loaded = sys.modules.get(module_name)
    loaded_path = Path(getattr(loaded, "__file__", "")).resolve() if loaded else None
    if loaded_path is not None and loaded_path.parent != SCRIPT_DIR:
        sys.modules.pop(module_name, None)
while str(SCRIPT_DIR) in sys.path:
    sys.path.remove(str(SCRIPT_DIR))
sys.path.insert(0, str(SCRIPT_DIR))

_io = import_module("01_io")
_admission = import_module("02_admission")
_exact = import_module("03_exact_match")
_tables = import_module("04_tables")
_contracts = import_module("05_contracts")
_runtime = import_module("06_runtime")
_isoform = import_module("07_isoform_admission")
_origin = import_module("08_reference_origin")
MIN_TRANSCRIPT_MEDIAN_TPM = _isoform.MIN_TRANSCRIPT_MEDIAN_TPM

read_tsv = _io.read_tsv
read_filtered_tsv = _io.read_filtered_tsv
registered_path = _io.registered_path
write_tsv_atomic = _io.write_tsv_atomic
validate_s4_tables = _admission.validate_s4_tables
screen_peptides_against_fasta = _exact.screen_peptides_against_fasta
build_s4_tables = _tables.build_s4_tables
ContractRegistry = _contracts.ContractRegistry
StageRunState = _runtime.StageRunState
write_stage_evidence = _runtime.write_stage_evidence


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_ri_{os.getpid()}"
    default_branch_root = PROJECT_ROOT / S2_ROOT_REL.parent
    branch_root = Path(os.environ.get(BRANCH_OUTPUT_ROOT_ENV, str(default_branch_root))).resolve()
    s2_root = branch_root / "02_sequence_context"
    s3_root = branch_root / "03_peptide"
    stage_root = branch_root / "04_risk_annotation"
    sequence_context_path = s2_root / "01_sequence_context_master.tsv"
    peptide_occurrence_path = s3_root / "02_peptide_occurrence.tsv"
    outputs = {
        "reference_origin_audit": stage_root / "09_reference_origin_audit.tsv",
        "risk_annotation": stage_root / "01_risk_annotation.tsv",
        "candidate_membership": stage_root / "02_candidate_membership.tsv",
        "s4_qc": stage_root / "03_qc.tsv",
        "additional_isoform_audit": stage_root / "04_additional_isoform_audit.tsv",
        "transcript_study_expression": stage_root / "07_transcript_study_expression.tsv",
        "event_transcript_expression": stage_root / "08_event_transcript_expression.tsv",
    }

    with StageRunState(stage_root, run_id, STAGE_ID) as state:
        s1_root = branch_root / "01_event_transcript"
        s1_done_path = s1_root / ".done"
        s1_done = json.loads(s1_done_path.read_text())
        if s1_done.get("status") != "complete" or s1_done.get("blocking_qc_status") != "pass":
            raise ValueError("Actual RI isoform S1 admission is not complete/pass")
        expression_inputs = {
            "s1_isoform_admission": s1_root / "06_isoform_admission.tsv",
            "s1_isoform_study_expression": s1_root / "07_isoform_study_expression.tsv",
            "s1_positive_patient_expression": s1_root / "08_positive_patient_expression.tsv",
            "s1_complete_marker": s1_done_path,
        }
        isoform_admission = read_tsv(expression_inputs["s1_isoform_admission"])
        isoform_study_expression = read_tsv(expression_inputs["s1_isoform_study_expression"])
        positive_patient_expression = read_tsv(expression_inputs["s1_positive_patient_expression"])
        from scripts.step_01_discovery.shared import junctions

        references = junctions.reference_files()
        canonical_fasta = registered_path(
            references,
            "reference_id",
            CANONICAL_REFERENCE_ID,
            CANONICAL_REFERENCE_ENV,
        )
        additional_fasta = registered_path(
            references,
            "reference_id",
            ADDITIONAL_REFERENCE_ID,
            ADDITIONAL_REFERENCE_ENV,
        )
        reference_translation_fasta = registered_path(
            references,
            "reference_id",
            ORIGIN_TRANSLATION_REFERENCE_ID,
            ORIGIN_TRANSLATION_REFERENCE_ENV,
        )
        inputs = {
            "s2_sequence_context": sequence_context_path,
            "s3_peptide_occurrence": peptide_occurrence_path,
            "gencode_reference_origin_annotation": reference_translation_fasta,
            "uniprot_canonical": canonical_fasta,
            "uniprot_additional_isoforms": additional_fasta,
        }
        inputs.update(expression_inputs)
        contexts = read_tsv(sequence_context_path)
        hla_i, total_occurrence_rows = read_filtered_tsv(
            peptide_occurrence_path,
            "mhc_class",
            "HLA_I",
        )
        validate_s4_tables(contexts, hla_i)

        detail = hla_i.copy()
        gtf_path = Path(
            references.loc[
                references.reference_id.eq("gencode_v49_primary_comprehensive_gtf"), "absolute_path"
            ].iloc[0]
        )
        inputs["gencode_reference_origin_gtf"] = gtf_path
        cdna_records = pd.DataFrame(
            [
                {
                    "uniprot_accession": "Q9BWT1-4",
                    "nucleotide_accession": "AK075134.1",
                    "protein_accession": "BAC11425.1",
                    "gene_id": "ENSG00000144354.16",
                    "relative_path": "02_publication_mainline/03b_RI/01_input/uniprot_source_cdna/AK075134.embl",
                    "evidence_url": "https://www.ebi.ac.uk/ena/browser/view/AK075134",
                }
            ]
        )
        for row in cdna_records.itertuples(index=False):
            inputs["source_cdna_" + row.nucleotide_accession] = PROJECT_ROOT / row.relative_path
        reference_audit = _origin.screen_reference_origins(
            detail,
            contexts,
            gtf_path,
            reference_translation_fasta,
            canonical_fasta,
            additional_fasta,
            cdna_records=cdna_records,
            project_root=PROJECT_ROOT,
        )
        tables = _origin.build_source_aware_tables(detail, reference_audit, _exact, _tables)
        tables["reference_origin_audit"] = reference_audit
        assert _isoform.PARAMETERS["reference_match_policy"] == _origin.REFERENCE_POLICY

        # Expression selection follows the existing source-specific self-risk gate.
        (
            tables["candidate_membership"],
            tables["transcript_study_expression"],
            tables["event_transcript_expression"],
            expression_qc,
        ) = _isoform.apply_isoform_admission(
            tables["candidate_membership"],
            contexts,
            isoform_admission,
            isoform_study_expression,
            positive_patient_expression,
        )
        tables["qc"] = pd.concat([tables["qc"], expression_qc], ignore_index=True)

        registry = ContractRegistry(PROJECT_ROOT)
        for contract_id, table_id, output_id in (
            ("ri_reference_origin_audit", "reference_origin_audit", "reference_origin_audit"),
            ("splicing_risk_annotation", "risk_annotation", "risk_annotation"),
            (
                "splicing_candidate_membership",
                "candidate_membership",
                "candidate_membership",
            ),
            ("s4_qc", "qc", "s4_qc"),
            (
                "ri_isoform_study_expression",
                "transcript_study_expression",
                "transcript_study_expression",
            ),
            (
                "ri_isoform_event_expression",
                "event_transcript_expression",
                "event_transcript_expression",
            ),
            (
                "splicing_additional_isoform_audit",
                "additional_isoform_audit",
                "additional_isoform_audit",
            ),
        ):
            table = tables[table_id]
            registry.validate_declared_columns(list(table.columns), label=contract_id)
            registry.validate_frame(contract_id, table)
            write_tsv_atomic(table, outputs[output_id])

        membership = tables["candidate_membership"]
        included = membership["candidate_membership_status"].eq("included")
        output_row_counts = {
            "reference_origin_audit": len(reference_audit),
            "risk_annotation": len(tables["risk_annotation"]),
            "candidate_membership": len(membership),
            "s4_qc": len(tables["qc"]),
            "additional_isoform_audit": len(tables["additional_isoform_audit"]),
            "transcript_study_expression": len(tables["transcript_study_expression"]),
            "event_transcript_expression": len(tables["event_transcript_expression"]),
        }
        write_stage_evidence(
            project_root=PROJECT_ROOT,
            stage_root=stage_root,
            run_id=run_id,
            stage_id=STAGE_ID,
            started_at_epoch=started,
            input_paths=inputs,
            output_paths=outputs,
            input_row_counts={
                "s2_sequence_context": len(contexts),
                "s3_peptide_occurrence": total_occurrence_rows,
            },
            output_row_counts=output_row_counts,
            counts_by_source={
                SOURCE_ID: {
                    "n_input": len(hla_i),
                    "n_pass": int(included.sum()),
                    "n_fail": int((~included).sum()),
                    "n_unique_events": membership.loc[included, "event_id"].nunique(),
                    "n_unique_contexts": membership.loc[included, "reconstruction_id"].nunique(),
                    "n_unique_peptides": membership.loc[included, "peptide_sequence"].nunique(),
                }
            },
            count_flow=[
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 1,
                    "step_id": "hla_i_occurrences",
                    "record_count": len(hla_i),
                },
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 2,
                    "step_id": "s4_retained_occurrences",
                    "record_count": int(included.sum()),
                },
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": 3,
                    "step_id": "s4_excluded_occurrences",
                    "record_count": int((~included).sum()),
                },
            ],
            warnings=[
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_id": "risk_annotation",
                    "warning_code": "absence_not_safety",
                    "warning_message": (
                        "absence of an exact AA match is risk annotation and does not "
                        "establish safety"
                    ),
                }
            ],
        )
        if tables["qc"]["status"].eq("fail").any():
            raise RuntimeError("Splicing S4 blocking QC failed")
        state.complete(
            {
                "blocking_qc_status": "pass",
                "output_manifest_sha256": "not_computed",
                "transcript_expression_rule": "actual_annotated_RI_isoform_event_positive_patient_median_TPM_gt1_and_GTEx_Class_I_IV",
                "transcript_expression_threshold": MIN_TRANSCRIPT_MEDIAN_TPM,
                "transcript_expression_scope": _isoform.EXPRESSION_POPULATION,
                "gtex_rule_version": "GTEx_V11_GENCODE_v47_tier_contract_v2.0",
                "isoform_admission_s1_run_id": s1_done["run_id"],
                "reference_match_policy": _origin.REFERENCE_POLICY,
            }
        )

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
