#!/usr/bin/env python3
# Biological logic | Gene fusions | S4 Reference and risk assessment
# Evaluate fusion HLA-I windows against canonical and additional UniProt proteins, GENCODE
# transcripts and GENCODE translations.
# Keep the sequence-level reason for each exclusion and the source-level membership
# of each survivor.
# These screens do not measure presentation.

"""Run Fusion S4 exact self/normal risk annotation for HLA-I peptides."""

from __future__ import annotations

from pathlib import Path
import importlib
import json
import os
import sys
import time
from datetime import datetime, timezone


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S4"
S3_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/03_peptide")
OUTPUT_ROOT_REL = Path("02_publication_mainline/02_fusion/02_output/04_risk_annotation")
UNIPROT_CANONICAL_DEFAULT = Path("/opt/gcneo/data/refdata/Uniprot/UP000005640_9606.fasta")
UNIPROT_ISOFORMS_DEFAULT = Path(
    "/opt/gcneo/data/refdata/Uniprot/UP000005640_9606_additional.fasta.gz"
)
# Exact-match alphabets, peptide lengths and reference-bundle filenames are
# visible in 01_input_data.py and 02_exact_match_screen.py because they define
# input admission and the biological calculation.
# =============================================================================


STAGE_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = STAGE_ROOT.parents[3]


def _load_local(filename: str, module_name: str):
    """Load one same-directory numbered script under a source-specific name."""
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
EXACT_MATCH = _load_local(
    "02_exact_match_screen.py",
    "s4_risk_annotation.02_exact_match_screen",
)
ANALYSIS = _load_local(
    "03_risk_analysis.py",
    "s4_risk_annotation.03_risk_analysis",
)
STAGE_OUTPUT = _load_local(
    "04_stage_output.py",
    "s4_risk_annotation.04_stage_output",
)

# Compatibility exports used by formal biological-boundary tests.
OCCURRENCE_COLUMNS = ANALYSIS.OCCURRENCE_COLUMNS
RISK_COLUMNS = ANALYSIS.RISK_COLUMNS
MEMBERSHIP_COLUMNS = ANALYSIS.MEMBERSHIP_COLUMNS
QC_COLUMNS = ANALYSIS.QC_COLUMNS
audit_map = ANALYSIS.audit_map
build_tables = ANALYSIS.build_tables
screen_exact_queries = EXACT_MATCH.screen_exact_queries
read_tsv = INPUT_DATA.read_tsv
write_tsv_atomic = STAGE_OUTPUT.write_tsv_atomic


def input_paths(
    uniprot_canonical: Path,
    uniprot_isoforms: Path,
    gencode_transcript: Path,
) -> dict[str, Path]:
    """Declare the original references and the appended ALL-region translation library."""
    s3_root = PROJECT_ROOT / S3_ROOT_REL
    return {
        "s3_peptide_occurrence": s3_root / "02_peptide_occurrence.tsv",
        "s3_done": s3_root / ".done",
        "uniprot_canonical_fasta": uniprot_canonical,
        "uniprot_isoform_fasta": uniprot_isoforms,
        "gencode_transcript_fasta": gencode_transcript,
        "gencode_ALL_translation_fasta": gencode_transcript.parent / INPUT_DATA.PROTEIN_FASTA_NAME,
    }


def output_paths() -> dict[str, Path]:
    """Return the unchanged three-table S4 output contract."""
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL
    return {
        "risk_annotation": stage_root / "01_risk_annotation.tsv",
        "candidate_membership": stage_root / "02_candidate_membership.tsv",
        "s4_qc": stage_root / "03_qc.tsv",
    }


def main() -> int:
    """Validate S3, screen exact matches, then atomically publish S4."""
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + (f"_fusion_{os.getpid()}")
    s3_root = PROJECT_ROOT / S3_ROOT_REL
    stage_root = PROJECT_ROOT / OUTPUT_ROOT_REL

    # Resolve and validate all references before changing formal S4 state.
    uniprot_canonical = INPUT_DATA.resolve_runtime_file(
        UNIPROT_CANONICAL_DEFAULT,
        "FUSION_UNIPROT_CANONICAL_FASTA",
        (".fa", ".fasta"),
    )
    uniprot_isoforms = INPUT_DATA.resolve_runtime_file(
        UNIPROT_ISOFORMS_DEFAULT,
        "FUSION_UNIPROT_ISOFORMS_FASTA",
        (".fa.gz", ".fasta.gz"),
    )
    gencode_transcript = INPUT_DATA.resolve_gencode_transcript_fasta()
    inputs = input_paths(
        uniprot_canonical,
        uniprot_isoforms,
        gencode_transcript,
    )
    outputs = output_paths()

    INPUT_DATA.validate_s3_completion(
        s3_root,
        PROJECT_ROOT,
        {"peptide_occurrence": inputs["s3_peptide_occurrence"]},
    )
    occurrences = read_tsv(inputs["s3_peptide_occurrence"])
    hla_i = INPUT_DATA.validate_occurrences(occurrences)
    aa_queries = {str(row["peptide_sequence"]).strip().upper() for row in hla_i}
    nt_queries = {str(row["mutant_peptide_coding_nt"]).strip().upper() for row in hla_i}
    aa_audit = screen_exact_queries(
        aa_queries,
        (uniprot_canonical, uniprot_isoforms),
        "aa",
    )
    nt_audit = screen_exact_queries(
        nt_queries,
        (gencode_transcript,),
        "nt",
    )
    risk_rows, membership, qc = build_tables(
        occurrences,
        aa_audit,
        nt_audit,
    )
    reached = {
        row["peptide_sequence"]
        for row in membership
        if row["candidate_membership_status"] == "included"
    }
    gencode_stats = {}
    gencode_aa_audit = screen_exact_queries(
        reached, (inputs["gencode_ALL_translation_fasta"],), "aa", statistics=gencode_stats
    )
    ANALYSIS.apply_gencode_filter(
        risk_rows, membership, qc, gencode_aa_audit, gencode_stats["n_reference_records_scanned"]
    )
    tables = {
        "risk_annotation": risk_rows,
        "candidate_membership": membership,
        "s4_qc": qc,
    }
    columns = {
        "risk_annotation": RISK_COLUMNS,
        "candidate_membership": MEMBERSHIP_COLUMNS,
        "s4_qc": QC_COLUMNS,
    }
    STAGE_OUTPUT.validate_output_contracts(PROJECT_ROOT, tables, columns)
    if any(row["status"] == "fail" for row in qc):
        raise RuntimeError("Fusion S4 blocking QC failed")

    state = STAGE_OUTPUT.start_stage(stage_root, run_id)
    try:
        for artifact_id in (
            "risk_annotation",
            "candidate_membership",
            "s4_qc",
        ):
            write_tsv_atomic(
                outputs[artifact_id],
                tables[artifact_id],
                columns[artifact_id],
            )
        outputs["gencode_reference_matches"] = stage_root / "04_gencode_reference_matches.tsv"
        write_tsv_atomic(
            outputs["gencode_reference_matches"],
            gencode_aa_audit.to_dict("records"),
            EXACT_MATCH.MATCH_AUDIT_COLUMNS,
        )
        n_included = sum(row["candidate_membership_status"] == "included" for row in membership)
        n_excluded = sum(row["candidate_membership_status"] == "excluded" for row in membership)
        STAGE_OUTPUT.write_stage_evidence(
            project_root=PROJECT_ROOT,
            stage_root=stage_root,
            run_id=run_id,
            started_at_epoch=started,
            input_paths=inputs,
            output_paths=outputs,
            counts={
                "n_input": len(hla_i),
                "n_risk_annotations": len(risk_rows),
                "n_included": n_included,
                "n_excluded": n_excluded,
            },
            count_flow=[
                {
                    "run_id": run_id,
                    "source_id": "Fusion",
                    "stage_id": STAGE_ID,
                    "step_order": order,
                    "step_id": step_id,
                    "record_count": count,
                }
                for order, step_id, count in (
                    (1, "hla_i_peptide_occurrences", len(hla_i)),
                    (2, "risk_reference_annotations", len(risk_rows)),
                    (3, "risk_retained_occurrences", n_included),
                    (4, "risk_excluded_occurrences", n_excluded),
                )
            ],
        )
        STAGE_OUTPUT.complete_stage(state)
    except BaseException as error:
        STAGE_OUTPUT.fail_stage(state, error)
        raise

    print(json.dumps({"run_id": run_id, "status": "complete"}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
