#!/usr/bin/env python3
# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Require recurrence ≥10% across all admitted pairs, median tumor TPM >10 among positive pairs, a
# protein-coding transcript with positive CDS length and GTEx class I–IV.
# Preserve the original transcript frequency even when another gate excludes the isoform.

"""Single-entry independent TAA S0 event-frequency and membership bundle."""

from __future__ import annotations
import os
import sys
import time
import uuid
from datetime import datetime, timezone
from importlib import import_module
from pathlib import Path


# ======================== PARAMETERS ========================
COHORT_ID_TEMPLATE = "GC_GEJC_{patient_count}_paired_RSEM"
FREQUENCY_LEVEL = "transcript_event_patient"
AGGREGATION_LEVEL = "cohort_transcript_event"
DEDUPLICATION_UNIT = "patient"
PAIRED_EVIDENCE_RULE = (
    "log2((tumor_tpm+1)/(adjacent_normal_tpm+1))>1;"
    "equivalent_tumor_tpm_gt_2_times_adjacent_normal_tpm_plus_1"
)
STAGE_ID = "TAA_S0_event_frequency"
PRIMARY_FREQUENCY_CUTOFF = 0.10
PRIMARY_POSITIVE_TUMOR_MEDIAN_TPM_CUTOFF = 10.0
PRIMARY_TRANSCRIPT_BIOTYPE = "protein_coding"
PRIMARY_CDS_LENGTH_RULE = "strictly_positive"
PRIMARY_GTEX_SAFETY_CLASSES = ("Class I", "Class II", "Class III", "Class IV")
# ============================================================


EVENT_FREQUENCY_ROOT = Path(__file__).resolve().parent
if str(EVENT_FREQUENCY_ROOT) not in sys.path:
    sys.path.insert(0, str(EVENT_FREQUENCY_ROOT))

_io = import_module("01_stage_io")
_admission = import_module("02_input_admission")
_expression = import_module("03_expression")
_gtex = import_module("04_gtex")
_gencode = import_module("05_gencode")
_bundle = import_module("07_bundle")
_membership = import_module("08_membership")
_run_state = import_module("09_run_state")

ContractRegistry = _io.ContractRegistry
write_tsv_atomic = _io.write_tsv_atomic
StageRunState = _run_state.StageRunState


PROJECT_ROOT = _io.locate_project_root(Path(__file__))

FREQUENCY_COLUMNS = (
    "source_id",
    "event_id",
    "event_key_version",
    "cohort_id",
    "transcript_id",
    "transcript_symbol",
    "gene_id",
    "gene_symbol",
    "n_positive",
    "n_evaluable",
    "frequency",
    "frequency_level",
    "aggregation_level",
    "deduplication_unit",
    "denominator_definition",
    "paired_evidence_rule",
    "median_tumor_tpm_positive",
    "median_normal_tpm_positive",
    "median_normal_tpm_all",
    "gtex_transcript_id",
    "gtex_join_status",
    "gtex_safety_class",
    "gtex_safety_membership",
    "gtex_rule_version",
)
MEMBERSHIP_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id",
    "transcript_symbol",
    "gene_id",
    "gene_symbol",
    "frequency_gate_status",
    "frequency_gate_reason",
    "n_positive",
    "n_evaluable",
    "frequency",
    "median_tumor_tpm_positive",
    "gtex_transcript_id",
    "gtex_join_status",
    "gtex_safety_class",
    "gtex_safety_membership",
    "evidence_boundary",
)
EXCLUSION_COLUMNS = ("source_id", "source_record_locator", "failed_step", "qc_reason")


def _run_id() -> str:
    return (
        f"{STAGE_ID}-{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}-{uuid.uuid4().hex[:8]}"
    )


def _classification_parameters(patient_count: int) -> dict[str, str]:
    return {
        "stage_id": STAGE_ID,
        "cohort_id": COHORT_ID_TEMPLATE.format(patient_count=patient_count),
        "frequency_level": FREQUENCY_LEVEL,
        "aggregation_level": AGGREGATION_LEVEL,
        "deduplication_unit": DEDUPLICATION_UNIT,
        "paired_evidence_rule": PAIRED_EVIDENCE_RULE,
    }


def _assert_parameter_alignment() -> None:
    """Keep the visible runner parameters identical to executable helper rules."""
    if PAIRED_EVIDENCE_RULE != _expression.HISTORICAL_PAIRED_EVIDENCE_RULE:
        raise ValueError("S0 paired-evidence parameter differs from executable rule")
    if PRIMARY_FREQUENCY_CUTOFF != _gtex.PRIMARY_FREQUENCY_CUTOFF:
        raise ValueError("S0 recurrence cutoff differs from executable rule")
    if PRIMARY_POSITIVE_TUMOR_MEDIAN_TPM_CUTOFF != _gtex.PRIMARY_TUMOR_TPM_CUTOFF:
        raise ValueError("S0 tumor-expression cutoff differs from executable rule")
    if frozenset(PRIMARY_GTEX_SAFETY_CLASSES) != _gtex.ALLOWED_PRIMARY_TIERS:
        raise ValueError("S0 admitted GTEx safety tiers differ from executable rule")


def main() -> int:
    """Admit inputs, calculate biology, validate contracts, and atomically publish S0."""
    inputs = _io.input_paths(PROJECT_ROOT)
    final_outputs = _io.output_paths(PROJECT_ROOT)
    final_root = final_outputs["frequency"].parent
    final_root.parent.mkdir(parents=True, exist_ok=True)
    run_id = _run_id()
    staged_root = _bundle.staging_root(final_root, run_id)
    if staged_root.exists():
        raise FileExistsError(f"TAA S0 staging root already exists: {staged_root}")
    staged_outputs = _io.output_paths(PROJECT_ROOT, staged_root)
    registry_contract = ContractRegistry(PROJECT_ROOT)
    _io.validate_output_contract_paths(PROJECT_ROOT, final_outputs, registry_contract)

    started_at_epoch = time.time()
    state = {
        "run_id": run_id,
        "stage_id": STAGE_ID,
        "started_at_epoch": started_at_epoch,
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    manager = StageRunState(staged_root, run_id, STAGE_ID)
    state["manager"] = manager
    with manager:
        cores = int(os.environ.get("TAA_CORES", "1"))
        if not 1 <= cores <= 40:
            raise ValueError(f"TAA_CORES must be within 1-40: {cores}")
        _assert_parameter_alignment()

        # Input admission: exact schemas, pair closure, bounded paths, no hashes.
        samples = _expression.load_rsem_file_manifest(inputs["rsem_file_manifest"])
        patients = tuple(dict.fromkeys(sample.patient_id for sample in samples))
        expected_pair_count = len(patients)
        pairs = _expression.build_pair_records(patients, samples)
        results_root = Path(
            os.environ.get("TAA_RSEM_RESULTS_ROOT", str(_expression.derive_results_root(samples)))
        )
        rsem_audit = _expression.validate_rsem_file_admission(samples, results_root)
        inputs["gencode_gtf"] = _admission.require_gtf(inputs["gencode_gtf"])
        transcript_registry = _gencode.load_transcript_metadata(inputs["gencode_gtf"])
        profiles, gtex_index = _gtex.load_gtex_profiles(inputs["gtex_profile"])

        # Expression and recurrence: one patient contributes once per transcript.
        classification_parameters = _classification_parameters(len(patients))
        if cores > 1:
            frequency, membership, exclusions, n_input = _membership.write_matrix_datatable(
                staged_outputs["tpm_matrix"],
                pairs,
                transcript_registry,
                profiles,
                gtex_index,
                cores,
                classification_parameters,
            )
            expression_backend = "r_data_table_parallel"
        else:
            frequency, membership, exclusions, n_input = _membership.write_matrix_stream(
                staged_outputs["tpm_matrix"],
                pairs,
                transcript_registry,
                profiles,
                gtex_index,
                classification_parameters,
            )

            expression_backend = "python_csv_reference"

        # Scientific partition and denominator QC before any public generation.
        if n_input != len(frequency) + len(exclusions):
            raise ValueError(
                f"S0 partition failure: input={n_input};pass={len(frequency)};"
                f"fail={len(exclusions)}"
            )
        included = sum(row["frequency_gate_status"] == "included" for row in membership)
        excluded = sum(row["frequency_gate_status"] == "excluded" for row in membership)
        if included + excluded != len(frequency):
            raise ValueError("S0 membership status partition is incomplete")
        for row in frequency:
            n_positive = int(row["n_positive"])
            n_evaluable = int(row["n_evaluable"])
            if (
                n_evaluable != expected_pair_count
                or not 0 <= n_positive <= n_evaluable
                or n_evaluable == 0
            ):
                raise ValueError("TAA transcript counts differ from the complete pair set")
            if not abs(float(row["frequency"]) - n_positive / n_evaluable) <= 1e-15:
                raise ValueError("TAA frequency must equal positive pairs divided by all pairs")

        # Stable TSV schemas, ordering, filenames, and row content are unchanged.
        registry_contract.validate_rows("common_event_frequency", frequency)
        registry_contract.validate_rows("common_event_membership", membership)
        registry_contract.validate_declared_columns(
            FREQUENCY_COLUMNS, label="TAA S0 event frequency"
        )
        registry_contract.validate_declared_columns(
            MEMBERSHIP_COLUMNS, label="TAA S0 event membership"
        )
        registry_contract.validate_rows("common_s0_exclusion", exclusions)
        registry_contract.validate_declared_columns(EXCLUSION_COLUMNS, label="TAA S0 exclusion")
        write_tsv_atomic(staged_outputs["frequency"], frequency, FREQUENCY_COLUMNS)
        write_tsv_atomic(staged_outputs["membership"], membership, MEMBERSHIP_COLUMNS)
        write_tsv_atomic(staged_outputs["exclusion"], exclusions, EXCLUSION_COLUMNS)
        qc = [
            {
                "source_id": "TAA",
                "stage_id": "S0",
                "check_id": "patient_pair_admission",
                "qc_status": "pass",
                "observed": len(pairs),
                "expected": len(patients),
            },
            {
                "source_id": "TAA",
                "stage_id": "S0",
                "check_id": "rsem_sample_file_set",
                "qc_status": "pass",
                "observed": rsem_audit.sample_count,
                "expected": len(pairs) * 2,
            },
            {
                "source_id": "TAA",
                "stage_id": "S0",
                "check_id": "input_partition",
                "qc_status": "pass",
                "observed": n_input,
                "expected": len(frequency) + len(exclusions),
            },
            {
                "source_id": "TAA",
                "stage_id": "S0",
                "check_id": "membership_partition",
                "qc_status": "pass",
                "observed": n_input,
                "expected": included + excluded + len(exclusions),
            },
            {
                "source_id": "TAA",
                "stage_id": "S0",
                "check_id": "frequency_recalculation",
                "qc_status": "pass",
                "observed": 0,
                "expected": 0,
            },
        ]
        registry_contract.validate_rows("common_s0_qc", qc)
        registry_contract.validate_declared_columns(tuple(qc[0]), label="TAA S0 QC")
        write_tsv_atomic(staged_outputs["qc"], qc, tuple(qc[0]))

        provenance_inputs = {
            "rsem_file_manifest": inputs["rsem_file_manifest"],
            "gencode_gtf": inputs["gencode_gtf"],
            "gtex_profile": inputs["gtex_profile"],
        }
        provenance_inputs.update(
            {
                f"rsem_{index:04d}_{path.name}": path
                for index, path in enumerate(rsem_audit.observed_files, start=1)
            }
        )
        counts = {
            "n_input": n_input,
            "n_pass": included,
            "n_fail": excluded + len(exclusions),
            "n_unique_events": included,
            "n_unique_contexts": 0,
            "n_unique_peptides": 0,
        }
        _bundle.complete_stage_without_hashes(
            project_root=PROJECT_ROOT,
            event_frequency_root=EVENT_FREQUENCY_ROOT,
            stage_root=staged_root,
            state=state,
            outputs=staged_outputs,
            inputs=provenance_inputs,
            parameters={
                "cores": cores,
                "expression_backend": expression_backend,
                "expected_pair_count": expected_pair_count,
                "observed_pair_count": len(patients),
                "cohort_id": classification_parameters["cohort_id"],
                "frequency_level": FREQUENCY_LEVEL,
                "aggregation_level": AGGREGATION_LEVEL,
                "deduplication_unit": DEDUPLICATION_UNIT,
                "paired_evidence_rule": PAIRED_EVIDENCE_RULE,
                "primary_frequency_cutoff": PRIMARY_FREQUENCY_CUTOFF,
                "primary_positive_tumor_median_tpm_strict_cutoff": PRIMARY_POSITIVE_TUMOR_MEDIAN_TPM_CUTOFF,
                "primary_transcript_biotype": PRIMARY_TRANSCRIPT_BIOTYPE,
                "primary_cds_length_rule": PRIMARY_CDS_LENGTH_RULE,
                "primary_gtex_safety_classes": list(PRIMARY_GTEX_SAFETY_CLASSES),
            },
            counts=counts,
            output_row_counts={
                "tpm_matrix": n_input,
                "frequency": len(frequency),
                "membership": len(membership),
                "exclusion": len(exclusions),
                "qc": len(qc),
            },
        )

    _bundle.rewrite_output_manifest_paths(PROJECT_ROOT, staged_root, final_root)
    _bundle.promote_staged_bundle(staged_root, final_root, run_id)
    print(
        f"TAA S0 complete: pairs={len(pairs)} transcripts={n_input} "
        f"included={included} excluded={excluded + len(exclusions)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
