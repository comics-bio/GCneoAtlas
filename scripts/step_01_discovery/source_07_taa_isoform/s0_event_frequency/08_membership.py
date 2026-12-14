# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Apply the same membership criteria to expression statistics from either matrix backend.
# Keep the pair numerator, denominator, positive-subset median, coding annotation and GTEx tier
# aligned to the same ENST.
# Report every failed gate so low recurrence and normal expression remain distinguishable.

"""TAA S0 expression classification shared by Python and data.table backends."""

from __future__ import annotations

import csv
import math
import os
import tempfile
import uuid
from importlib import import_module
from pathlib import Path

_expression = import_module("03_expression")
_gtex = import_module("04_gtex")
_gencode = import_module("05_gencode")


def classify_expression_row(
    transcript_id,
    source_gene_id,
    source_transcript_symbol,
    source_gene_symbol,
    metrics,
    registry,
    profiles,
    gtex_index,
    *,
    stage_id: str,
    cohort_id: str,
    frequency_level: str,
    aggregation_level: str,
    deduplication_unit: str,
    paired_evidence_rule: str,
):
    """Apply the same biological gates regardless of expression-compute backend."""
    transcript = registry.get(transcript_id)
    if transcript is None:
        return (
            None,
            None,
            {
                "source_id": "TAA",
                "source_record_locator": transcript_id,
                "failed_step": stage_id,
                "qc_reason": "exact_versioned_transcript_absent_from_gencode_v49",
            },
        )
    if (
        source_gene_id != transcript.gene_id
        or (
            source_transcript_symbol is not None
            and source_transcript_symbol != transcript.transcript_symbol
        )
        or (source_gene_symbol is not None and source_gene_symbol != transcript.gene_symbol)
    ):
        return (
            None,
            None,
            {
                "source_id": "TAA",
                "source_record_locator": transcript_id,
                "failed_step": stage_id,
                "qc_reason": "rsem_gencode_versioned_identity_or_symbol_mismatch",
            },
        )
    event_id = _gencode.format_taa_event_id(transcript.transcript_symbol)
    gtex = _gtex.annotate_gtex_membership(transcript_id, profiles, gtex_index)
    passed = _gtex.primary_membership(
        float(metrics["frequency"]),
        metrics["median_tumor_tpm_positive"],
        str(gtex["gtex_safety_class"]),
        transcript.transcript_type,
        transcript.cds_length_nt,
    )
    failures = _gtex.primary_membership_failures(
        float(metrics["frequency"]),
        metrics["median_tumor_tpm_positive"],
        str(gtex["gtex_safety_class"]),
        transcript.transcript_type,
        transcript.cds_length_nt,
    )
    tumor_median = metrics["median_tumor_tpm_positive"]
    normal_positive_median = metrics["median_normal_tpm_positive"]
    frequency_row = {
        "source_id": "TAA",
        "event_id": event_id,
        "event_key_version": "2.0.0",
        "cohort_id": cohort_id,
        "transcript_id": transcript_id,
        "transcript_symbol": transcript.transcript_symbol,
        "gene_id": transcript.gene_id,
        "gene_symbol": transcript.gene_symbol,
        "n_positive": metrics["n_positive"],
        "n_evaluable": metrics["n_evaluable"],
        "frequency": metrics["frequency"],
        "frequency_level": frequency_level,
        "aggregation_level": aggregation_level,
        "deduplication_unit": deduplication_unit,
        "denominator_definition": "admitted patients with one tumor and one adjacent-normal RSEM file and finite nonnegative TPM for this transcript",
        "paired_evidence_rule": paired_evidence_rule,
        "median_tumor_tpm_positive": (
            tumor_median if tumor_median is not None else "not_available"
        ),
        "median_normal_tpm_positive": (
            normal_positive_median if normal_positive_median is not None else "not_available"
        ),
        "median_normal_tpm_all": metrics["median_normal_tpm_all"],
        **gtex,
    }
    membership_row = {
        "source_id": "TAA",
        "event_id": event_id,
        "transcript_id": transcript_id,
        "transcript_symbol": transcript.transcript_symbol,
        "gene_id": transcript.gene_id,
        "gene_symbol": transcript.gene_symbol,
        "frequency_gate_status": "included" if passed else "excluded",
        "frequency_gate_reason": (
            "all_taa_primary_membership_gates_passed" if passed else ";".join(failures)
        ),
        "n_positive": metrics["n_positive"],
        "n_evaluable": metrics["n_evaluable"],
        "frequency": metrics["frequency"],
        "median_tumor_tpm_positive": (
            tumor_median if tumor_median is not None else "not_available"
        ),
        "gtex_transcript_id": gtex["gtex_transcript_id"],
        "gtex_join_status": gtex["gtex_join_status"],
        "gtex_safety_class": gtex["gtex_safety_class"],
        "gtex_safety_membership": gtex["gtex_safety_membership"],
        "evidence_boundary": "paired_expression_and_normal_tissue_membership_for_non_mutant_taa_isoform",
    }
    return frequency_row, membership_row, None


def _classification_kwargs(parameters: dict[str, str]) -> dict[str, str]:
    required = {
        "stage_id",
        "cohort_id",
        "frequency_level",
        "aggregation_level",
        "deduplication_unit",
        "paired_evidence_rule",
    }
    if set(parameters) != required:
        raise ValueError(f"TAA S0 classification parameter mismatch: {sorted(parameters)}")
    return parameters


def write_matrix_stream(
    path: Path,
    pairs,
    registry,
    profiles,
    gtex_index,
    parameters: dict[str, str],
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]], int]:
    """Write the controlled TPM matrix while deriving public event rows."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    matrix_columns = ["transcript_id", "gene_id"]
    for pair in pairs:
        matrix_columns.extend([f"{pair.patient_id}.Tumor_TPM", f"{pair.patient_id}.Normal_TPM"])
    frequency_rows: list[dict[str, object]] = []
    membership_rows: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    n_input = 0
    try:
        with temporary.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(matrix_columns)
            for (
                transcript_id,
                source_gene_id,
                source_transcript_symbol,
                source_gene_symbol,
                paired_values,
            ) in _expression.iter_paired_tpm_matrix(pairs):
                n_input += 1
                writer.writerow(
                    [transcript_id, source_gene_id]
                    + [value for pair_values in paired_values for value in pair_values]
                )
                metrics = _expression.recurrence_metrics(paired_values)
                frequency_row, membership_row, exclusion = classify_expression_row(
                    transcript_id,
                    source_gene_id,
                    source_transcript_symbol,
                    source_gene_symbol,
                    metrics,
                    registry,
                    profiles,
                    gtex_index,
                    **_classification_kwargs(parameters),
                )
                if exclusion is not None:
                    exclusions.append(exclusion)
                else:
                    frequency_rows.append(frequency_row)
                    membership_rows.append(membership_row)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
    return frequency_rows, membership_rows, exclusions, n_input


def _optional_metric(value: str, label: str):
    if value == "":
        return None
    try:
        parsed = float(value)
    except ValueError as error:
        raise ValueError(f"Invalid data.table metric {label}: {value}") from error
    if not math.isfinite(parsed) or parsed < 0.0:
        raise ValueError(f"Negative or non-finite data.table metric {label}: {value}")
    return parsed


def write_matrix_datatable(
    path: Path,
    pairs,
    registry,
    profiles,
    gtex_index,
    cores: int,
    parameters: dict[str, str],
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]], int]:
    """Assemble RSEM inputs in parallel, then reuse the exact Python biology gates."""
    path.parent.mkdir(parents=True, exist_ok=True)
    frequency_rows: list[dict[str, object]] = []
    membership_rows: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    seen_transcripts: set[str] = set()
    with tempfile.TemporaryDirectory(prefix=".taa_s0_datatable_", dir=path.parent) as directory:
        work = Path(directory)
        matrix_temporary = work / path.name
        metrics_path = work / "rsem_metrics.tsv"
        _expression.assemble_rsem_tpm_datatable(
            pairs,
            work / "rsem_pair_manifest.tsv",
            matrix_temporary,
            metrics_path,
            cores,
        )
        with metrics_path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if tuple(reader.fieldnames or ()) != _expression.RSEM_DATATABLE_METRICS_HEADER:
                raise ValueError("TAA data.table metrics schema changed after backend validation")
            for row_number, row in enumerate(reader, start=2):
                transcript_id = row["transcript_id"]
                if transcript_id in seen_transcripts:
                    raise ValueError(
                        f"Duplicate transcript_id in data.table metrics: {transcript_id}"
                    )
                seen_transcripts.add(transcript_id)
                n_positive = int(row["n_positive"])
                n_evaluable = int(row["n_evaluable"])
                if n_evaluable != len(pairs) or not 0 <= n_positive <= n_evaluable:
                    raise ValueError(f"Invalid data.table denominator at metrics row {row_number}")
                frequency = float(row["frequency"])
                if abs(frequency - n_positive / n_evaluable) > 1e-15:
                    raise ValueError(f"Invalid data.table frequency at metrics row {row_number}")
                metrics = {
                    "n_positive": n_positive,
                    "n_evaluable": n_evaluable,
                    "frequency": frequency,
                    "median_tumor_tpm_positive": _optional_metric(
                        row["median_tumor_tpm_positive"], "median_tumor_tpm_positive"
                    ),
                    "median_normal_tpm_positive": _optional_metric(
                        row["median_normal_tpm_positive"], "median_normal_tpm_positive"
                    ),
                    "median_normal_tpm_all": _optional_metric(
                        row["median_normal_tpm_all"], "median_normal_tpm_all"
                    ),
                }
                if metrics["median_normal_tpm_all"] is None:
                    raise ValueError(f"Missing normal median at metrics row {row_number}")
                frequency_row, membership_row, exclusion = classify_expression_row(
                    transcript_id,
                    row["gene_id"],
                    row["transcript_symbol"] or None,
                    row["gene_symbol"] or None,
                    metrics,
                    registry,
                    profiles,
                    gtex_index,
                    **_classification_kwargs(parameters),
                )
                if exclusion is not None:
                    exclusions.append(exclusion)
                else:
                    frequency_rows.append(frequency_row)
                    membership_rows.append(membership_row)
        if not seen_transcripts:
            raise ValueError("TAA data.table metrics contain no transcripts")
        os.replace(matrix_temporary, path)
    return frequency_rows, membership_rows, exclusions, len(seen_transcripts)
