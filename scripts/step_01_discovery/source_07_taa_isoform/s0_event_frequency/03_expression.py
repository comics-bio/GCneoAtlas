# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Pair one Tumor and one Normal RSEM measurement per patient.
# For each transcript, count the pair positive when tumor TPM + 1 > 2 × (normal TPM + 1).
# Equality fails.
# Count all admitted pairs in the denominator and calculate the positive-patient
# median separately.

"""Stage-local paired RSEM admission, TPM assembly, and recurrence primitives.

The sample sheet supplies one tumor and one
adjacent-normal RSEM ``isoforms.results`` file per patient.  No merged RDS or
matrix is read by this module.
"""

from __future__ import annotations

import csv
import math
import os
import re
import shutil
import subprocess
import sys
from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path
from statistics import median
from typing import Iterator, Sequence

RSEM_FILE_MANIFEST_HEADER = ("patientID", "condition", "file_path")
RSEM_RESULT_HEADER = (
    "transcript_id",
    "gene_id",
    "length",
    "effective_length",
    "expected_count",
    "TPM",
    "FPKM",
    "IsoPct",
)
RSEM_DATATABLE_METRICS_HEADER = (
    "transcript_id",
    "gene_id",
    "transcript_symbol",
    "gene_symbol",
    "n_positive",
    "n_evaluable",
    "frequency",
    "median_tumor_tpm_positive",
    "median_normal_tpm_positive",
    "median_normal_tpm_all",
)
VERSIONED_ENST_PATTERN = re.compile(r"^ENST[0-9]+\.[0-9]+$")
VERSIONED_ENSG_PATTERN = re.compile(r"^ENSG[0-9]+\.[0-9]+$")
RSEM_TRANSCRIPT_IDENTIFIER_PATTERN = re.compile(
    r"^(?P<transcript_id>ENST[0-9]+\.[0-9]+)_(?P<transcript_symbol>\S+)$"
)
RSEM_GENE_IDENTIFIER_PATTERN = re.compile(r"^(?P<gene_id>ENSG[0-9]+\.[0-9]+)_(?P<gene_symbol>\S+)$")
EXPECTED_CONDITIONS = frozenset({"Tumor", "Normal"})
HISTORICAL_PAIRED_EVIDENCE_RULE = (
    "log2((tumor_tpm+1)/(adjacent_normal_tpm+1))>1;"
    "equivalent_tumor_tpm_gt_2_times_adjacent_normal_tpm_plus_1"
)


@dataclass(frozen=True)
class SampleRecord:
    file_path: Path
    patient_id: str
    condition: str


@dataclass(frozen=True)
class PairRecord:
    patient_id: str
    tumor: SampleRecord
    normal: SampleRecord


@dataclass(frozen=True)
class RsemAdmissionAudit:
    """Lightweight file-set and exact-header admission before the S0 data pass."""

    sample_count: int
    observed_files: tuple[Path, ...]


def _exact_dict_reader(path: Path, expected_header: Sequence[str]) -> csv.DictReader:
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty input: {path}")
    handle = path.open("r", encoding="utf-8", newline="")
    reader = csv.DictReader(handle, delimiter="\t" if path.suffix != ".csv" else ",")
    if tuple(reader.fieldnames or ()) != tuple(expected_header):
        handle.close()
        raise ValueError(
            f"Exact schema mismatch for {path}: "
            f"observed={tuple(reader.fieldnames or ())};expected={tuple(expected_header)}"
        )
    reader._taa_handle = handle  # type: ignore[attr-defined]
    return reader


def _close_reader(reader: csv.DictReader) -> None:
    handle = getattr(reader, "_taa_handle", None)
    if handle is not None:
        handle.close()


def load_rsem_file_manifest(path: Path) -> tuple[SampleRecord, ...]:
    """Use explicit sample and tissue columns without parsing historical filenames."""
    reader = _exact_dict_reader(Path(path), RSEM_FILE_MANIFEST_HEADER)
    records: list[SampleRecord] = []
    try:
        for row_number, row in enumerate(reader, start=2):
            if any(
                row[field] != row[field].strip() or not row[field]
                for field in RSEM_FILE_MANIFEST_HEADER
            ):
                raise ValueError(
                    f"Blank or whitespace-padded RSEM manifest field at row {row_number}"
                )
            file_path = Path(row["file_path"])
            if not file_path.is_absolute():
                file_path = path.parent / file_path
            if row["condition"] not in {"Tumor", "Normal"}:
                raise ValueError(f"Invalid tissue role at row {row_number}")
            records.append(
                SampleRecord(
                    file_path=file_path,
                    patient_id=row["patientID"],
                    condition=row["condition"],
                )
            )
    finally:
        _close_reader(reader)
    if not records:
        raise ValueError("RSEM file manifest contains no samples")
    paths = [str(record.file_path.resolve()) for record in records]
    if len(paths) != len(set(paths)):
        raise ValueError("RSEM file manifest contains duplicate file paths")
    return tuple(records)


def build_pair_records(
    patients: Sequence[str], samples: Sequence[SampleRecord]
) -> tuple[PairRecord, ...]:
    """Require exact patient-set closure and one Tumor plus one Normal per patient."""
    by_patient: dict[str, dict[str, SampleRecord]] = {}
    for sample in samples:
        conditions = by_patient.setdefault(sample.patient_id, {})
        if sample.condition in conditions:
            raise ValueError(f"Duplicate {sample.condition} sample in a pair")
        conditions[sample.condition] = sample
    if set(patients) != set(by_patient):
        missing = sorted(set(patients) - set(by_patient))
        extra = sorted(set(by_patient) - set(patients))
        raise ValueError(f"Patient-set closure failure: missing={missing[:5]};extra={extra[:5]}")
    pairs = []
    for patient in patients:
        roles = by_patient[patient]
        if set(roles) != EXPECTED_CONDITIONS:
            raise ValueError("Each pair requires exactly one Tumor and one Normal")
        pairs.append(PairRecord(patient, roles["Tumor"], roles["Normal"]))
    return tuple(pairs)


def _finite_nonnegative(value: object, label: str) -> float:
    try:
        number = float(str(value))
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid numeric {label}: {value}") from error
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"Non-finite or negative {label}: {value}")
    return number


def parse_rsem_transcript_identifier(value: str) -> tuple[str, str | None]:
    """Split the registered RSEM ENST-symbol compound without dropping version."""
    identifier = str(value).strip()
    if VERSIONED_ENST_PATTERN.fullmatch(identifier):
        return identifier, None
    match = RSEM_TRANSCRIPT_IDENTIFIER_PATTERN.fullmatch(identifier)
    if match is None:
        raise ValueError(f"Invalid RSEM transcript identifier: {value}")
    return match.group("transcript_id"), match.group("transcript_symbol")


def parse_rsem_gene_identifier(value: str) -> tuple[str, str | None]:
    """Split the registered RSEM ENSG-symbol compound without dropping version."""
    identifier = str(value).strip()
    if VERSIONED_ENSG_PATTERN.fullmatch(identifier):
        return identifier, None
    match = RSEM_GENE_IDENTIFIER_PATTERN.fullmatch(identifier)
    if match is None:
        raise ValueError(f"Invalid RSEM gene identifier: {value}")
    return match.group("gene_id"), match.group("gene_symbol")


def validate_rsem_file_admission(
    samples: Sequence[SampleRecord], results_root: Path
) -> RsemAdmissionAudit:
    """Validate declared paths, containment, and exact headers without a full scan.

    Full row, ordered-identity, duplicate, and numeric validation is deliberately
    performed in the single lockstep S0 computation pass. Keeping admission
    lightweight avoids reading every large RSEM file twice.
    """
    if not samples:
        raise ValueError("RSEM file manifest contains no admitted samples")
    declared = {sample.file_path.resolve() for sample in samples}
    if len(declared) != len(samples):
        raise ValueError("RSEM admission contains duplicate resolved file paths")
    root = Path(results_root).resolve()
    if not root.is_dir() or root == Path(root.anchor):
        raise ValueError(f"RSEM results root is missing or unsafe: {root}")
    missing = sorted(str(path) for path in declared if not path.is_file())
    if missing:
        raise FileNotFoundError(f"Missing declared RSEM files: {missing[:5]}")
    escaped = sorted(str(path) for path in declared if path != root and root not in path.parents)
    if escaped:
        raise ValueError(f"Declared RSEM files escape results root: {escaped[:5]}")
    for sample in samples:
        reader = _exact_dict_reader(sample.file_path, RSEM_RESULT_HEADER)
        _close_reader(reader)
    return RsemAdmissionAudit(len(samples), tuple(sorted(declared)))


def paired_tpm_evidence(tumor_tpm: float, normal_tpm: float) -> bool:
    """Apply the historical ``log2((Tumor + 1) / (Normal + 1)) > 1`` rule."""
    tumor = _finite_nonnegative(tumor_tpm, "tumor_tpm")
    normal = _finite_nonnegative(normal_tpm, "adjacent_normal_tpm")
    return tumor + 1.0 > 2.0 * (normal + 1.0)


def recurrence_metrics(
    paired_values: Sequence[tuple[float, float]],
) -> dict[str, object]:
    """Compute one transcript's paired evidence with explicit numerator/denominator."""
    if not paired_values:
        raise ValueError("Cannot compute transcript recurrence with zero denominator")
    normalized = [
        (
            _finite_nonnegative(tumor, "tumor_tpm"),
            _finite_nonnegative(normal, "adjacent_normal_tpm"),
        )
        for tumor, normal in paired_values
    ]
    positives = [
        (tumor, normal) for tumor, normal in normalized if paired_tpm_evidence(tumor, normal)
    ]
    n_evaluable = len(normalized)
    n_positive = len(positives)
    return {
        "n_positive": n_positive,
        "n_evaluable": n_evaluable,
        "frequency": n_positive / n_evaluable,
        "median_tumor_tpm_positive": (
            median([value[0] for value in positives]) if positives else None
        ),
        "median_normal_tpm_positive": (
            median([value[1] for value in positives]) if positives else None
        ),
        "median_normal_tpm_all": median([value[1] for value in normalized]),
    }


def iter_paired_tpm_matrix(
    pairs: Sequence[PairRecord],
) -> Iterator[tuple[str, str, str | None, str | None, tuple[tuple[float, float], ...]]]:
    """Validate and compute all admitted RSEM files in one lockstep data pass."""
    if not pairs:
        raise ValueError("No admitted RSEM patient pairs")
    ordered_samples = [sample for pair in pairs for sample in (pair.tumor, pair.normal)]
    with ExitStack() as stack:
        readers: list[csv.DictReader] = []
        for sample in ordered_samples:
            handle = stack.enter_context(sample.file_path.open("r", encoding="utf-8", newline=""))
            reader = csv.DictReader(handle, delimiter="\t")
            if tuple(reader.fieldnames or ()) != RSEM_RESULT_HEADER:
                raise ValueError(f"RSEM schema changed after preflight: {sample.file_path}")
            readers.append(reader)
        seen_transcripts: set[str] = set()
        row_number = 1
        while True:
            rows = [next(reader, None) for reader in readers]
            if all(row is None for row in rows):
                break
            if any(row is None for row in rows):
                raise ValueError("RSEM row-count mismatch across admitted samples")
            concrete = [row for row in rows if row is not None]
            row_number += 1
            raw_transcript = concrete[0]["transcript_id"]
            raw_gene = concrete[0]["gene_id"]
            if any(row["transcript_id"] != raw_transcript for row in concrete):
                raise ValueError(
                    f"RSEM transcript identity/order mismatch at data row {row_number}"
                )
            if any(row["gene_id"] != raw_gene for row in concrete):
                raise ValueError(f"RSEM gene identity/order mismatch at data row {row_number}")
            transcript_id, transcript_symbol = parse_rsem_transcript_identifier(raw_transcript)
            gene_id, gene_symbol = parse_rsem_gene_identifier(raw_gene)
            if transcript_id in seen_transcripts:
                raise ValueError(f"Duplicate transcript_id across RSEM rows: {transcript_id}")
            seen_transcripts.add(transcript_id)
            values = []
            for index in range(0, len(concrete), 2):
                for row in (concrete[index], concrete[index + 1]):
                    for field in (
                        "length",
                        "effective_length",
                        "expected_count",
                        "TPM",
                        "FPKM",
                        "IsoPct",
                    ):
                        _finite_nonnegative(row[field], f"{field} at RSEM data row {row_number}")
                values.append(
                    (
                        _finite_nonnegative(concrete[index]["TPM"], "tumor_tpm"),
                        _finite_nonnegative(concrete[index + 1]["TPM"], "adjacent_normal_tpm"),
                    )
                )
            yield transcript_id, gene_id, transcript_symbol, gene_symbol, tuple(values)
        if not seen_transcripts:
            raise ValueError("Admitted RSEM result files contain no transcript rows")


def _rscript_executable() -> Path:
    """Resolve Rscript from the active Conda environment before PATH fallback."""
    configured = os.environ.get("TAA_RSCRIPT", "").strip()
    if configured:
        candidate = Path(configured)
        if not candidate.is_file():
            raise FileNotFoundError(f"TAA_RSCRIPT does not exist: {candidate}")
        return candidate
    environment_candidate = Path(sys.executable).with_name(
        "Rscript.exe" if os.name == "nt" else "Rscript"
    )
    if environment_candidate.is_file():
        return environment_candidate
    discovered = shutil.which("Rscript")
    if not discovered:
        raise FileNotFoundError("Rscript was not found for the data.table S0 backend")
    return Path(discovered)


def write_rsem_pair_work_manifest(path: Path, pairs: Sequence[PairRecord]) -> None:
    """Write the exact admitted sample order consumed by the data.table backend."""
    if not pairs:
        raise ValueError("Cannot write an empty RSEM pair work manifest")
    columns = ("sample_index", "patient_id", "condition", "matrix_column", "file_path")
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        sample_index = 0
        for pair in pairs:
            for sample in (pair.tumor, pair.normal):
                sample_index += 1
                writer.writerow(
                    {
                        "sample_index": sample_index,
                        "patient_id": pair.patient_id,
                        "condition": sample.condition,
                        "matrix_column": f"{pair.patient_id}.{sample.condition}_TPM",
                        "file_path": str(sample.file_path),
                    }
                )


def assemble_rsem_tpm_datatable(
    pairs: Sequence[PairRecord],
    work_manifest: Path,
    matrix_output: Path,
    metrics_output: Path,
    cores: int,
) -> None:
    """Run the validated multi-process data.table RSEM assembly backend."""
    if not 1 <= int(cores) <= 40:
        raise ValueError(f"TAA cores must be within 1-40: {cores}")
    write_rsem_pair_work_manifest(work_manifest, pairs)
    script = Path(__file__).with_name("06_assemble_rsem_tpm.R")
    if not script.is_file():
        raise FileNotFoundError(f"Missing TAA data.table backend: {script}")
    environment = os.environ.copy()
    environment.update(
        {
            "TAA_RSEM_PAIR_MANIFEST": str(Path(work_manifest).resolve()),
            "TAA_RSEM_TPM_OUTPUT": str(Path(matrix_output).resolve()),
            "TAA_RSEM_METRICS_OUTPUT": str(Path(metrics_output).resolve()),
            "TAA_CORES": str(int(cores)),
        }
    )
    result = subprocess.run(
        [str(_rscript_executable()), "--vanilla", str(script)],
        check=False,
        capture_output=True,
        text=True,
        env=environment,
    )
    if result.returncode != 0:
        detail = result.stderr.strip() or result.stdout.strip() or "no R diagnostic"
        raise RuntimeError(f"TAA data.table RSEM backend failed: {detail}")
    for path, label in (
        (Path(matrix_output), "TPM matrix"),
        (Path(metrics_output), "RSEM metrics"),
    ):
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"TAA data.table backend did not create {label}: {path}")
    metrics_reader = _exact_dict_reader(Path(metrics_output), RSEM_DATATABLE_METRICS_HEADER)
    try:
        if next(metrics_reader, None) is None:
            raise RuntimeError("TAA data.table backend created an empty metrics table")
    finally:
        _close_reader(metrics_reader)


def derive_results_root(samples: Sequence[SampleRecord]) -> Path:
    """Derive a bounded common scan root when no explicit root override is set."""
    if not samples:
        raise ValueError("Cannot derive RSEM root from an empty file manifest")
    common = Path(os.path.commonpath([str(sample.file_path.resolve()) for sample in samples]))
    if common.is_file():
        common = common.parent
    if common == Path(common.anchor):
        raise ValueError("RSEM files lack a bounded common root; set TAA_RSEM_RESULTS_ROOT")
    return common
