#!/usr/bin/env python3
# Biological logic | Neojunctions | S4 Reference and risk assessment
# Screen HLA-I occurrences against paired WT sequences, GENCODE translations and canonical and
# additional UniProt proteins.
# For remaining associations require the mapped transcript to exceed 10 median tumor TPM in at
# least one study, counting zero-expression tumors.
# Preserve occurrence-level exclusions.

"""Splicing S4: ordered exact-AA self-risk annotation for HLA-I peptides."""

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
SOURCE_ID = "Splicing"
S2_ROOT_REL = Path("02_publication_mainline/03_splicing/02_output/02_sequence_context")
S3_ROOT_REL = Path("02_publication_mainline/03_splicing/02_output/03_peptide")
OUTPUT_ROOT_REL = Path("02_publication_mainline/03_splicing/02_output/04_risk_annotation")
CANONICAL_REFERENCE_ID = "uniprot_canonical_human"
ADDITIONAL_REFERENCE_ID = "uniprot_additional_human_isoforms"
WT_TRANSCRIPT_POOL_REFERENCE_ID = "gencode_v49_protein_coding_translation"
CANONICAL_REFERENCE_ENV = "SPLICING_UNIPROT_CANONICAL"
ADDITIONAL_REFERENCE_ENV = "SPLICING_UNIPROT_ADDITIONAL_ISOFORMS"
WT_TRANSCRIPT_POOL_REFERENCE_ENV = "SPLICING_GENCODE_TRANSLATION"
# ============================================================


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parents[3]
sys.path.insert(1, str(PROJECT_ROOT))
from scripts.step_01_discovery.shared.transcript_expression import (  # noqa: E402 - requires runtime setup above
    MIN_TRANSCRIPT_MEDIAN_TPM,
    load_transcript_expression,
    apply_transcript_expression_gate,
)

LOCAL_MODULE_NAMES = (
    "01_io",
    "02_admission",
    "03_exact_match",
    "04_tables",
    "05_contracts",
    "06_runtime",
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

read_tsv = _io.read_tsv
read_filtered_tsv = _io.read_filtered_tsv
registered_path = _io.registered_path
write_tsv_atomic = _io.write_tsv_atomic
admit_s4_inputs = _admission.admit_s4_inputs
validate_observed_row_count = _admission.validate_observed_row_count
validate_s4_tables = _admission.validate_s4_tables
attach_wt_exact_match = _exact.attach_wt_exact_match
peptides_after_wt_subtraction = _exact.peptides_after_wt_subtraction
screen_peptides_against_fasta = _exact.screen_peptides_against_fasta
screen_gene_peptides_against_gencode = _exact.screen_gene_peptides_against_gencode
build_s4_tables = _tables.build_s4_tables
ContractRegistry = _contracts.ContractRegistry
StageRunState = _runtime.StageRunState
write_stage_evidence = _runtime.write_stage_evidence
log_message = _runtime.log_message


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_splicing_{os.getpid()}"
    s2_root = PROJECT_ROOT / S2_ROOT_REL
    s3_root = PROJECT_ROOT / S3_ROOT_REL
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    sequence_context_path = s2_root / "01_sequence_context_master.tsv"
    peptide_occurrence_path = s3_root / "02_peptide_occurrence.tsv"
    outputs = {
        "risk_annotation": stage_root / "01_risk_annotation.tsv",
        "candidate_membership": stage_root / "02_candidate_membership.tsv",
        "s4_qc": stage_root / "03_qc.tsv",
        "additional_isoform_audit": stage_root / "04_additional_isoform_audit.tsv",
        "transcript_study_expression": stage_root / "07_transcript_study_expression.tsv",
        "event_transcript_expression": stage_root / "08_event_transcript_expression.tsv",
        "gencode_reference_hits": stage_root / "05_gencode_reference_hits.tsv",
    }

    with StageRunState(stage_root, run_id, STAGE_ID) as state:
        expression, study_sizes, expression_inputs = load_transcript_expression(
            PROJECT_ROOT,
            paired_table=stage_root.parent / "00_event_frequency" / "08_paired_sample_manifest.tsv",
        )
        log_message(stage_root, "STEP 1/6 Read references and S2/S3 inputs")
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
        wt_transcript_pool_fasta = registered_path(
            references,
            "reference_id",
            WT_TRANSCRIPT_POOL_REFERENCE_ID,
            WT_TRANSCRIPT_POOL_REFERENCE_ENV,
        )
        inputs = {
            "s2_sequence_context": sequence_context_path,
            "s2_done": s2_root / ".done",
            "s3_peptide_occurrence": peptide_occurrence_path,
            "s3_done": s3_root / ".done",
            "gencode_wt_transcript_pool": wt_transcript_pool_fasta,
            "uniprot_canonical": canonical_fasta,
            "uniprot_additional_isoforms": additional_fasta,
        }
        for name, path in inputs.items():
            log_message(stage_root, f"INPUT {name}: {path}")
        admission = admit_s4_inputs(
            PROJECT_ROOT,
            s2_root,
            s3_root,
            sequence_context_path,
            peptide_occurrence_path,
        )
        inputs.update(expression_inputs)
        contexts = read_tsv(sequence_context_path)
        hla_i, total_occurrence_rows = read_filtered_tsv(
            peptide_occurrence_path,
            "mhc_class",
            "HLA_I",
        )
        validate_observed_row_count(
            len(contexts),
            int(admission["s2_context_row_count"]),
            "S2 sequence context",
        )
        validate_observed_row_count(
            total_occurrence_rows,
            int(admission["s3_occurrence_row_count"]),
            "S3 peptide occurrence",
        )
        validate_s4_tables(contexts, hla_i)
        log_message(
            stage_root,
            f"INPUT rows: contexts={len(contexts)} S3={total_occurrence_rows} HLA_I={len(hla_i)} unique_peptides={hla_i.peptide_sequence.nunique()}",
        )

        log_message(stage_root, "STEP 2/6 Same-reconstruction full WT exact match")
        detail_with_wt = attach_wt_exact_match(hla_i, contexts)
        after_wt = detail_with_wt.loc[~detail_with_wt["wt_exact_match"]]
        log_message(
            stage_root,
            f"WT excluded_occurrences={len(detail_with_wt) - len(after_wt)} remaining_occurrences={len(after_wt)}",
        )
        gene_peptide_pairs = set(
            zip(
                after_wt["wt_pool_gene_id"].astype(str),
                after_wt["peptide_sequence"].astype(str),
                strict=True,
            )
        )
        log_message(
            stage_root,
            f"STEP 3/6 All-gene GENCODE scan unique_peptides={after_wt.peptide_sequence.nunique()} source_gene_peptide_pairs={len(gene_peptide_pairs)}",
        )
        scan_started = time.monotonic()
        gencode_hit_rows: list[dict[str, object]] = []
        wt_transcript_pool_matches = screen_gene_peptides_against_gencode(
            gene_peptide_pairs, wt_transcript_pool_fasta, gencode_hit_rows
        )
        gencode_hits = pd.DataFrame(gencode_hit_rows, columns=_exact.GENCODE_HIT_COLUMNS)
        gencode_hits = gencode_hits.drop_duplicates().sort_values(
            [
                "peptide_sequence",
                "candidate_gene_id",
                "reference_protein_id",
                "match_start_aa_1based",
            ],
            kind="stable",
            ignore_index=True,
        )
        gencode_match_peptides = {peptide for gene, peptide in wt_transcript_pool_matches}
        wt_pool_excluded = detail_with_wt["wt_exact_match"].astype(bool) | detail_with_wt[
            "peptide_sequence"
        ].isin(gencode_match_peptides)
        log_message(
            stage_root,
            f"GENCODE matched_peptides={len(gencode_match_peptides)} hit_positions={len(gencode_hits)} elapsed_seconds={time.monotonic() - scan_started:.3f}",
        )
        scan_peptides = set(detail_with_wt.loc[~wt_pool_excluded, "peptide_sequence"].astype(str))
        log_message(
            stage_root, f"STEP 4/6 UniProt canonical scan unique_peptides={len(scan_peptides)}"
        )
        scan_started = time.monotonic()
        canonical_matches = screen_peptides_against_fasta(scan_peptides, canonical_fasta)
        log_message(
            stage_root,
            f"CANONICAL matched_peptides={len(canonical_matches)} elapsed_seconds={time.monotonic() - scan_started:.3f}",
        )
        additional_peptides = scan_peptides - set(canonical_matches)
        log_message(
            stage_root,
            f"STEP 5/6 UniProt additional scan unique_peptides={len(additional_peptides)} skipped_canonical={len(canonical_matches)}",
        )
        scan_started = time.monotonic()
        additional_matches = screen_peptides_against_fasta(additional_peptides, additional_fasta)
        log_message(
            stage_root,
            f"ADDITIONAL matched_peptides={len(additional_matches)} elapsed_seconds={time.monotonic() - scan_started:.3f}",
        )
        log_message(stage_root, "STEP 6/6 Ordered membership, QC and export")
        tables = build_s4_tables(
            detail_with_wt,
            wt_transcript_pool_matches,
            canonical_matches,
            additional_matches,
        )

        # Expression selection follows the existing source-specific self-risk gate.
        (
            tables["candidate_membership"],
            tables["transcript_study_expression"],
            tables["event_transcript_expression"],
            expression_qc,
        ) = apply_transcript_expression_gate(
            tables["candidate_membership"], contexts, expression, study_sizes
        )
        tables["qc"] = pd.concat([tables["qc"], expression_qc], ignore_index=True)

        registry = ContractRegistry(PROJECT_ROOT)
        for contract_id, table_id, output_id in (
            ("splicing_risk_annotation", "risk_annotation", "risk_annotation"),
            (
                "splicing_candidate_membership",
                "candidate_membership",
                "candidate_membership",
            ),
            ("s4_qc", "qc", "s4_qc"),
            (
                "splice_transcript_study_expression",
                "transcript_study_expression",
                "transcript_study_expression",
            ),
            (
                "splice_event_transcript_expression",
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
            log_message(
                stage_root,
                f"OUTPUT {outputs[output_id]} rows={len(table)} bytes={outputs[output_id].stat().st_size}",
            )

        # A normalized reference-hit sidecar, joined through peptide + source gene.
        registry.validate_declared_columns(
            list(gencode_hits.columns), label="splicing_gencode_reference_hits"
        )
        registry.validate_frame("splicing_gencode_reference_hits", gencode_hits)
        write_tsv_atomic(gencode_hits, outputs["gencode_reference_hits"])
        log_message(
            stage_root,
            f"OUTPUT {outputs['gencode_reference_hits']} rows={len(gencode_hits)} bytes={outputs['gencode_reference_hits'].stat().st_size}",
        )

        membership = tables["candidate_membership"]
        included = membership["candidate_membership_status"].eq("included")
        for status, group in membership.groupby("self_risk_status", sort=True):
            log_message(
                stage_root,
                f"PARTITION {status}: occurrences={len(group)} unique_peptides={group.peptide_sequence.nunique()}",
            )
        for row in tables["qc"].itertuples(index=False):
            log_message(
                stage_root, f"QC {row.check_id}: {row.status} observed={row.observed_value}"
            )
        output_row_counts = {
            "risk_annotation": len(tables["risk_annotation"]),
            "candidate_membership": len(membership),
            "s4_qc": len(tables["qc"]),
            "additional_isoform_audit": len(tables["additional_isoform_audit"]),
            "transcript_study_expression": len(tables["transcript_study_expression"]),
            "event_transcript_expression": len(tables["event_transcript_expression"]),
            "gencode_reference_hits": len(gencode_hits),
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
                "transcript_expression_rule": "at_least_one_retained_mapped_transcript_any_study_median_TPM_gt10",
                "transcript_expression_threshold": MIN_TRANSCRIPT_MEDIAN_TPM,
                "transcript_expression_scope": "all_tumors_per_study_including_zeros; retain_only_passing_transcript_occurrences",
            }
        )

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
