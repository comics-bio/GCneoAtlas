# Biological logic | Tumor-associated isoforms | S4 Reference and risk assessment
# Resolve the expression membership, selected isoforms, coding context and peptide occurrence
# tables for the same TAA workflow.
# Maintain separate paths for reference evidence and candidate decisions so an exact hit can be
# traced to the affected source.

"""TAA S4 paths, formal table contracts, and atomic TSV I/O."""

from __future__ import annotations

import csv
import os
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

OUTPUT_FILENAMES = {
    "risk_annotation": "01_risk_annotation.tsv",
    "candidate_membership": "02_candidate_membership.tsv",
    "s4_qc": "03_qc.tsv",
    "reference_catalogue": "04_reference_translation_catalogue.tsv",
    "reference_matches": "05_peptide_reference_matches.tsv.gz",
    "filter_counts": "06_filter_event_peptide_counts.tsv",
    "candidate_sets": "07_candidate_transcript_sets.tsv",
}


@dataclass(frozen=True)
class ArtifactContract:
    contract_id: str
    relative_directory: str
    filename: str
    primary_key_id: str


class ContractRegistry:
    """Minimal self-contained reader for the approved formal TSV registries."""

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
    def _assert_unique(rows: list[dict[str, str]], fields: tuple[str, ...], label: str) -> None:
        seen: set[tuple[str, ...]] = set()
        for row_number, row in enumerate(rows, start=1):
            key = tuple(row.get(field, "").strip() for field in fields)
            if any(not value for value in key) or key in seen:
                raise ValueError(f"Blank or duplicate {label} key at row {row_number}: {key}")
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
        values = list(columns)
        duplicates = sorted({field for field in values if values.count(field) > 1})
        registered = {row["field_name"] for row in self.field_rows}
        unregistered = sorted(set(values) - registered)
        if duplicates or unregistered:
            raise ValueError(
                f"Formal column contract failure for {label}: "
                f"duplicates={duplicates};unregistered={unregistered}"
            )


def read_tsv(path: Path) -> list[dict[str, str]]:
    source = Path(path)
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty TSV: {source}")
    with source.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = tuple(reader.fieldnames or ())
        if not fields or any(not field for field in fields) or len(fields) != len(set(fields)):
            raise ValueError(f"Malformed TSV header: {source}")
        return list(reader)


def write_tsv_atomic(
    path: Path,
    rows: list[dict[str, object]],
    columns: tuple[str, ...] | list[str],
) -> None:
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
    resolved = Path(anchor).resolve()
    for candidate in (resolved, *resolved.parents):
        if (candidate / "scripts/step_01_discovery/shared/table_keys.py").is_file():
            return candidate
    raise FileNotFoundError(f"Cannot locate 02_project root from {anchor}")


def mainline_root(project_root: Path) -> Path:
    override = os.environ.get("TAA_MAINLINE_ROOT", "").strip()
    return (
        Path(override).resolve()
        if override
        else Path(project_root) / "02_publication_mainline" / "05_TAA"
    )


def output_paths(project_root: Path) -> dict[str, Path]:
    root = mainline_root(project_root) / "02_output" / "04_risk_annotation"
    return {artifact_id: root / filename for artifact_id, filename in OUTPUT_FILENAMES.items()}


def validate_output_contract_paths(
    project_root: Path,
    contract_paths: Mapping[str, Path],
    registry: ContractRegistry,
) -> None:
    source_root = mainline_root(project_root).resolve()
    mismatches: dict[str, tuple[str, str]] = {}
    for contract_id, observed_path in contract_paths.items():
        contract = registry.artifact(contract_id)
        expected = (source_root / contract.relative_directory / contract.filename).resolve()
        observed = Path(observed_path).resolve()
        if observed != expected:
            mismatches[contract_id] = (str(observed), str(expected))
    if mismatches:
        raise ValueError(f"Formal output path contract mismatch: {mismatches}")
