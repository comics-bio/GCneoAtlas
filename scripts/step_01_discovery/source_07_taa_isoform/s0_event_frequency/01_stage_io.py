# Biological logic | Tumor-associated isoforms | S0 Event frequency
# Resolve the paired RSEM sheet, GTEx transcript profile and GENCODE annotation used
# to calculate transcript recurrence.
# Keep per-transcript frequency measurements distinct from the final membership decisions and
# ensure each table is written at its declared grain.

"""TAA S0 paths and stable output-contract routing."""

from __future__ import annotations

import csv
import os
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

OUTPUT_FILENAMES = {
    "tpm_matrix": "00_transcript_tpm_matrix.tsv",
    "frequency": "01_event_frequency_master.tsv",
    "membership": "02_event_membership.tsv",
    "exclusion": "03_exclusion_audit.tsv",
    "qc": "04_qc.tsv",
}


@dataclass(frozen=True)
class ArtifactContract:
    contract_id: str
    relative_directory: str
    filename: str
    primary_key_id: str


class ContractRegistry:
    """Minimal self-contained view of the approved artifact/key/field registries."""

    def __init__(self, project_root: Path):
        from scripts.step_01_discovery.shared.table_keys import table_keys

        self.contract_rows, self.key_rows, self.field_rows = table_keys(annotated=False)
        self._assert_unique(self.contract_rows, ("contract_id",), "contract")
        self._assert_unique(self.key_rows, ("key_id", "field_ordinal"), "key-field ordinal")
        self._assert_unique(self.field_rows, ("field_name",), "field dictionary")
        dictionary_fields = {row["field_name"] for row in self.field_rows}
        key_ids = {row["key_id"] for row in self.key_rows}
        missing_fields = sorted({row["field_name"] for row in self.key_rows} - dictionary_fields)
        missing_keys = sorted(
            {row["primary_key_id"] for row in self.contract_rows if row["primary_key_id"]} - key_ids
        )
        if missing_fields or missing_keys:
            raise ValueError(
                "Formal contract cross-reference failure: "
                f"missing_fields={missing_fields};missing_keys={missing_keys}"
            )

    @staticmethod
    def _read_tsv(path: Path) -> list[dict[str, str]]:
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing formal contract registry: {path}")
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows = list(reader)
        fields = tuple(reader.fieldnames or ())
        if not fields or any(not field for field in fields) or len(fields) != len(set(fields)):
            raise ValueError(f"Malformed formal contract header: {path}")
        if not rows:
            raise ValueError(f"Empty formal contract registry: {path}")
        return rows

    @staticmethod
    def _assert_unique(rows: list[dict[str, str]], fields: tuple[str, ...], label: str) -> None:
        seen: set[tuple[str, ...]] = set()
        for row in rows:
            key = tuple(row.get(field, "") for field in fields)
            if any(not value for value in key) or key in seen:
                raise ValueError(f"Blank or duplicate {label} key: {key}")
            seen.add(key)

    def artifact(self, contract_id: str) -> ArtifactContract:
        matches = [row for row in self.contract_rows if row["contract_id"] == contract_id]
        if len(matches) != 1:
            raise KeyError(f"Expected one contract row for {contract_id}")
        row = matches[0]
        return ArtifactContract(
            contract_id=row["contract_id"],
            relative_directory=row["relative_directory"],
            filename=row["filename"],
            primary_key_id=row["primary_key_id"],
        )

    def _key_requirements(self, key_id: str) -> tuple[tuple[str, str], ...]:
        rows = [row for row in self.key_rows if row["key_id"] == key_id]
        if not rows:
            raise KeyError(f"Unknown formal key: {key_id}")
        rows.sort(key=lambda row: int(row["field_ordinal"]))
        return tuple((row["field_name"], row["required"]) for row in rows)

    def validate_rows(self, contract_id: str, rows: list[dict[str, object]]) -> None:
        """Fail on blank required material or duplicate formal primary keys."""
        requirements = self._key_requirements(self.artifact(contract_id).primary_key_id)
        fields = tuple(field for field, _requirement in requirements)
        required = {field for field, requirement in requirements if requirement == "true"}
        seen: set[tuple[str, ...]] = set()
        for row_number, row in enumerate(rows, start=1):
            key = tuple(str(row.get(field, "")).strip() for field in fields)
            if any(not str(row.get(field, "")).strip() for field in required):
                raise ValueError(
                    f"Blank formal key at {contract_id} row {row_number}: {dict(zip(fields, key))}"
                )
            if key in seen:
                raise ValueError(
                    f"Duplicate formal key at {contract_id} row {row_number}: "
                    f"{dict(zip(fields, key))}"
                )
            seen.add(key)

    def validate_declared_columns(
        self, columns: tuple[str, ...] | list[str], *, label: str
    ) -> None:
        """Reject duplicate or unregistered formal output columns."""
        values = list(columns)
        duplicates = sorted({field for field in values if values.count(field) > 1})
        registered = {row["field_name"] for row in self.field_rows}
        unregistered = sorted(set(values) - registered)
        if duplicates or unregistered:
            raise ValueError(
                f"Formal column contract failure for {label}: "
                f"duplicates={duplicates};unregistered={unregistered}"
            )


def write_tsv_atomic(
    path: Path,
    rows: list[dict[str, object]],
    columns: tuple[str, ...] | list[str],
) -> None:
    """Atomically write one stable UTF-8/LF TSV without hidden field inference."""
    destination = Path(path)
    declared = tuple(columns)
    if not declared or len(declared) != len(set(declared)):
        raise ValueError(f"Invalid declared TSV columns: {destination}")
    unknown = sorted({field for row in rows for field in row} - set(declared))
    if unknown:
        raise ValueError(f"Rows contain undeclared columns for {destination}: {unknown}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.{uuid.uuid4().hex}.tmp")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=declared,
                delimiter="\t",
                extrasaction="raise",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)


def locate_project_root(anchor: Path) -> Path:
    """Locate 02_project from its machine-readable formal contract registry."""
    resolved = Path(anchor).resolve()
    for candidate in (resolved, *resolved.parents):
        if (candidate / "scripts/step_01_discovery/shared/table_keys.py").is_file():
            return candidate
    raise FileNotFoundError(f"Cannot locate 02_project root from {anchor}")


def mainline_root(project_root: Path) -> Path:
    """Resolve the TAA publication mainline, allowing controlled test overrides."""
    override = os.environ.get("TAA_MAINLINE_ROOT", "").strip()
    return (
        Path(override).resolve()
        if override
        else Path(project_root) / "02_publication_mainline" / "05_TAA"
    )


def input_paths(project_root: Path) -> dict[str, Path]:
    inputs = mainline_root(project_root) / "01_input"
    return {
        "rsem_file_manifest": inputs / "rsem_samples.tsv",
        "gtex_profile": inputs / "gtex_v11_transcript_tissue_tpm.tsv",
        "gencode_gtf": Path(
            os.environ.get(
                "TAA_GENCODE_GTF",
                "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.primary_assembly.annotation.gtf",
            )
        ),
    }


def output_paths(project_root: Path, root: Path | None = None) -> dict[str, Path]:
    """Return stable formal filenames under either the final or staging root."""
    output_root = (
        Path(root)
        if root is not None
        else mainline_root(project_root) / "02_output" / "00_event_frequency"
    )
    return {
        artifact_id: output_root / filename for artifact_id, filename in OUTPUT_FILENAMES.items()
    }


def validate_output_contract_paths(
    project_root: Path,
    outputs: Mapping[str, Path],
    contract_registry: object,
) -> None:
    """Require every final output to retain its registered public location."""
    contract_ids = {
        "tpm_matrix": "taa_transcript_tpm_matrix",
        "frequency": "common_event_frequency",
        "membership": "common_event_membership",
        "exclusion": "common_s0_exclusion",
        "qc": "common_s0_qc",
    }
    source_root = mainline_root(project_root).resolve()
    mismatches: dict[str, tuple[str, str]] = {}
    for output_id, contract_id in contract_ids.items():
        contract = contract_registry.artifact(contract_id)
        expected = (source_root / contract.relative_directory / contract.filename).resolve()
        observed = Path(outputs[output_id]).resolve()
        if observed != expected:
            mismatches[contract_id] = (str(observed), str(expected))
    if mismatches:
        raise ValueError(f"Formal output path contract mismatch: {mismatches}")
