#!/usr/bin/env python3
# Biological logic | Annotated splice junctions | S4 Reference and risk assessment
# Screen for cross-gene matches, then require the mapped ENST to have median tumor
# TPM >10 in at least one study.
# Audit every remaining event–peptide pair for competing origins across GENCODE,
# UniProt and contaminants.
# Identical WT sequence alone does not exclude an annotated junction.

"""Annotated_SJ S4: ordered exact-AA self-risk annotation for HLA-I peptides."""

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
SOURCE_ID = "Annotated_SJ"
S2_ROOT_REL = Path("02_publication_mainline/03c_annotated_SJ/02_output/02_sequence_context")
S3_ROOT_REL = Path("02_publication_mainline/03c_annotated_SJ/02_output/03_peptide")
OUTPUT_ROOT_REL = Path("02_publication_mainline/03c_annotated_SJ/02_output/04_risk_annotation")
CANONICAL_REFERENCE_ID = "uniprot_canonical_human"
ADDITIONAL_REFERENCE_ID = "uniprot_additional_human_isoforms"
WT_TRANSCRIPT_POOL_REFERENCE_ID = "gencode_v49_protein_coding_translation"
GENE_ANNOTATION_REFERENCE_ID = "gencode_v49_primary_comprehensive_gtf"
CANONICAL_REFERENCE_ENV = "ANNOTATED_SJ_UNIPROT_CANONICAL"
ADDITIONAL_REFERENCE_ENV = "ANNOTATED_SJ_UNIPROT_ADDITIONAL_ISOFORMS"
WT_TRANSCRIPT_POOL_REFERENCE_ENV = "ANNOTATED_SJ_GENCODE_TRANSLATION"
GENE_ANNOTATION_REFERENCE_ENV = "ANNOTATED_SJ_GENE_ANNOTATION"
GENOME_REFERENCE_ID = "grch38_primary_assembly_fasta"
CONTAMINANTS_REFERENCE_ID = "maxquant_standard_contaminants"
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
    "07_junction_origin",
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
_origin = import_module("07_junction_origin")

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
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_annotated_sj_{os.getpid()}"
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
        "uniprot_reference_hits": stage_root / "06_uniprot_reference_hits.tsv",
        "origin_positions": stage_root / "09_junction_origin_positions.tsv",
        "origin_reference_hits": stage_root / "10_junction_reference_origins.tsv",
        "origin_peptide_summary": stage_root / "11_junction_peptide_origin_summary.tsv",
        "origin_cds_qc": stage_root / "12_reference_CDS_origin_QC.tsv",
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
        gene_annotation = registered_path(
            references,
            "reference_id",
            GENE_ANNOTATION_REFERENCE_ID,
            GENE_ANNOTATION_REFERENCE_ENV,
        )
        genome_fasta = registered_path(
            references, "reference_id", GENOME_REFERENCE_ID, "ANNOTATED_SJ_GENOME_FASTA"
        )
        contaminants_fasta = registered_path(
            references, "reference_id", CONTAMINANTS_REFERENCE_ID, "ANNOTATED_SJ_CONTAMINANTS_FASTA"
        )
        inputs = {
            "s2_sequence_context": sequence_context_path,
            "s2_done": s2_root / ".done",
            "s3_peptide_occurrence": peptide_occurrence_path,
            "s3_done": s3_root / ".done",
            "gencode_wt_transcript_pool": wt_transcript_pool_fasta,
            "gencode_gene_annotation": gene_annotation,
            "uniprot_canonical": canonical_fasta,
            "uniprot_additional_isoforms": additional_fasta,
            "genome_fasta": genome_fasta,
            "contaminants_fasta": contaminants_fasta,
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

        log_message(stage_root, "STEP 2/6 Attach native same-gene sequence identity for annotation")
        detail_with_wt = attach_wt_exact_match(hla_i, contexts)
        gene_peptide_pairs = set(
            zip(
                detail_with_wt.wt_pool_gene_id.astype(str),
                detail_with_wt.peptide_sequence.astype(str),
            )
        )
        log_message(stage_root, f"STEP 3/6 GENCODE cross-gene scan pairs={len(gene_peptide_pairs)}")
        gencode_hit_rows = []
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
        log_message(
            stage_root,
            "Resolve UniProt GN using full GENCODE GTF gene identity, including pseudogenes",
        )
        symbols = (
            _exact.gencode_symbol_gene_map(wt_transcript_pool_fasta, gene_annotation)
            if gene_peptide_pairs
            else {}
        )
        log_message(stage_root, "STEP 4/6 UniProt canonical gene-resolved scan")
        canonical_matches, canonical_hits = _exact.screen_gene_peptides_against_uniprot(
            gene_peptide_pairs, canonical_fasta, symbols, CANONICAL_REFERENCE_ID
        )
        log_message(stage_root, "STEP 5/6 UniProt additional gene-resolved scan")
        additional_matches, additional_hits = _exact.screen_gene_peptides_against_uniprot(
            gene_peptide_pairs, additional_fasta, symbols, ADDITIONAL_REFERENCE_ID
        )
        uniprot_hits = pd.concat([canonical_hits, additional_hits], ignore_index=True)
        log_message(stage_root, "STEP 6/6 Cross-gene membership, QC and export")
        tables = build_s4_tables(
            detail_with_wt,
            wt_transcript_pool_matches,
            canonical_matches,
            additional_matches,
            uniprot_hits,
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

        log_message(stage_root, "Apply position-aware exact-AA junction origin gate")
        n_before_origin = int(
            tables["candidate_membership"].candidate_membership_status.eq("included").sum()
        )
        tables["candidate_membership"], origin_tables = _origin.apply_junction_origin_gate(
            tables["candidate_membership"],
            contexts,
            wt_transcript_pool_fasta,
            canonical_fasta,
            additional_fasta,
            gene_annotation,
            genome_fasta,
            contaminants_fasta,
        )
        tables.update(origin_tables)
        # Keep the initial cross-gene evidence and add the final origin decision.
        origin_fields = [
            "junction_origin_rule",
            "same_gene_match_policy",
            "junction_specificity_status",
            "junction_origin_class",
        ]
        assert tables["risk_annotation"][list(_origin.POSITION_KEY)].equals(
            tables["candidate_membership"][list(_origin.POSITION_KEY)]
        )
        for field in origin_fields:
            tables["risk_annotation"][field] = tables["candidate_membership"][field]
        n_after_origin = int(
            tables["candidate_membership"].candidate_membership_status.eq("included").sum()
        )
        tables["qc"] = pd.concat(
            [
                tables["qc"],
                pd.DataFrame(
                    [
                        dict(
                            source_id=SOURCE_ID,
                            stage_id=STAGE_ID,
                            check_id="junction_origin_gate",
                            status="pass",
                            observed_value=n_after_origin,
                            detail=f"{n_before_origin} prior-admitted positions; {n_before_origin - n_after_origin} excluded; exact AA; all reference positions evaluated",
                        )
                    ]
                ),
            ],
            ignore_index=True,
        )

        registry = ContractRegistry(PROJECT_ROOT)
        for name, frame in origin_tables.items():
            registry.validate_declared_columns(list(frame.columns), label=name)
            registry.validate_frame("annotated_sj_" + name, frame)
            write_tsv_atomic(frame, outputs[name])
        registry.validate_declared_columns(
            list(uniprot_hits.columns), label="annotated_sj_uniprot_reference_hits"
        )
        registry.validate_frame("annotated_sj_uniprot_reference_hits", uniprot_hits)
        write_tsv_atomic(uniprot_hits, outputs["uniprot_reference_hits"])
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
            "uniprot_reference_hits": len(uniprot_hits),
            **{name: len(frame) for name, frame in origin_tables.items()},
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
            raise RuntimeError("Annotated_SJ S4 blocking QC failed")
        state.complete(
            {
                "blocking_qc_status": "pass",
                "output_manifest_sha256": "not_computed",
                "transcript_expression_rule": "at_least_one_retained_mapped_transcript_any_study_median_TPM_gt10",
                "transcript_expression_threshold": MIN_TRANSCRIPT_MEDIAN_TPM,
                "transcript_expression_scope": "all_tumors_per_study_including_zeros; retain_only_passing_transcript_occurrences",
                "uniprot_gene_identity_method": "full_GTF_all_gene_types_plus_translation_headers_unique_symbol",
                "junction_origin_rule": _origin.ORIGIN_RULE,
                "same_gene_match_policy": "allow_only_same_exact_junction_at_peptide_position",
                "junction_origin_unresolved_policy": "exclude_with_explicit_audit",
                "junction_origin_comparison": "exact_AA_not_IL_collapsed",
            }
        )

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
