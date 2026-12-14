# Biological logic | Gene fusions | S0 Event frequency
# Check the grain of the declared fusion tables before accepting records.
# An event key can recur in the carrier table because it is associated with different patients.
# Validate the full key of each table to distinguish that expected multiplicity from duplication.

"""Load and cross-validate machine-readable formal table/key contracts."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class ArtifactContract:
    """One formal artifact contract row."""

    contract_id: str
    source_scope: str
    stage_id: str
    artifact_id: str
    relative_directory: str
    filename: str
    row_grain: str
    primary_key_id: str
    parent_artifact_id: str
    join_cardinality: str
    duplicate_policy: str


class ContractRegistry:
    """Validated view of the three approved contract registries."""

    def __init__(self, project_root: Path):
        self.project_root = Path(project_root).resolve()
        from scripts.step_01_discovery.shared.table_keys import table_keys

        self.contract_rows, self.key_rows, self.field_rows = table_keys(annotated=False)
        self._validate()

    @staticmethod
    def _read_tsv(path: Path) -> list[dict[str, str]]:
        if not path.is_file():
            raise FileNotFoundError(f"Missing formal contract registry: {path}")
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows = list(reader)
        if not reader.fieldnames or any(not field for field in reader.fieldnames):
            raise ValueError(f"Malformed formal contract header: {path}")
        if not rows:
            raise ValueError(f"Empty formal contract registry: {path}")
        return rows

    @staticmethod
    def _assert_unique(rows: list[dict[str, str]], fields: tuple[str, ...], label: str) -> None:
        seen: set[tuple[str, ...]] = set()
        duplicates: list[tuple[str, ...]] = []
        for row in rows:
            key = tuple(row.get(field, "") for field in fields)
            if any(not value for value in key):
                raise ValueError(f"Blank {label} key: {key}")
            if key in seen:
                duplicates.append(key)
            seen.add(key)
        if duplicates:
            raise ValueError(f"Duplicate {label} keys: {duplicates[:5]}")

    def _validate(self) -> None:
        self._assert_unique(self.contract_rows, ("contract_id",), "contract")
        self._assert_unique(self.key_rows, ("key_id", "field_ordinal"), "key-field ordinal")
        self._assert_unique(self.field_rows, ("field_name",), "field dictionary")

        dictionary_fields = {row["field_name"] for row in self.field_rows}
        key_ids = {row["key_id"] for row in self.key_rows}
        missing_key_fields = sorted(
            {row["field_name"] for row in self.key_rows} - dictionary_fields
        )
        missing_key_ids = sorted(
            {row["primary_key_id"] for row in self.contract_rows if row["primary_key_id"]} - key_ids
        )
        if missing_key_fields or missing_key_ids:
            raise ValueError(
                "Formal contract cross-reference failure: "
                f"missing_fields={missing_key_fields};missing_keys={missing_key_ids}"
            )
        for key_id in key_ids:
            ordinals = sorted(
                int(row["field_ordinal"]) for row in self.key_rows if row["key_id"] == key_id
            )
            if ordinals != list(range(1, len(ordinals) + 1)):
                raise ValueError(f"Non-contiguous key ordinals for {key_id}: {ordinals}")

    def key_fields(self, key_id: str) -> tuple[str, ...]:
        """Return fields in the approved key order."""
        rows = [row for row in self.key_rows if row["key_id"] == key_id]
        if not rows:
            raise KeyError(f"Unknown formal key: {key_id}")
        rows.sort(key=lambda row: int(row["field_ordinal"]))
        return tuple(row["field_name"] for row in rows)

    def key_requirements(self, key_id: str) -> tuple[tuple[str, str], ...]:
        """Return key fields with their true or conditional admission requirement."""
        rows = [row for row in self.key_rows if row["key_id"] == key_id]
        if not rows:
            raise KeyError(f"Unknown formal key: {key_id}")
        rows.sort(key=lambda row: int(row["field_ordinal"]))
        return tuple((row["field_name"], row["required"]) for row in rows)

    def artifact(self, contract_id: str) -> ArtifactContract:
        """Return one artifact contract by stable contract ID."""
        matches = [row for row in self.contract_rows if row["contract_id"] == contract_id]
        if len(matches) != 1:
            raise KeyError(f"Expected one contract row for {contract_id}")
        row = matches[0]
        return ArtifactContract(
            contract_id=row["contract_id"],
            source_scope=row["source_scope"],
            stage_id=row["stage_id"],
            artifact_id=row["artifact_id"],
            relative_directory=row["relative_directory"],
            filename=row["filename"],
            row_grain=row["row_grain"],
            primary_key_id=row["primary_key_id"],
            parent_artifact_id=row["parent_artifact_id"],
            join_cardinality=row["join_cardinality"],
            duplicate_policy=row["duplicate_policy"],
        )

    def validate_rows(self, contract_id: str, rows: list[dict[str, object]]) -> None:
        """Fail on blank or duplicate primary keys for a formal artifact."""
        contract = self.artifact(contract_id)
        requirements = self.key_requirements(contract.primary_key_id)
        fields = tuple(field for field, _ in requirements)
        required_fields = {field for field, requirement in requirements if requirement == "true"}
        seen: set[tuple[str, ...]] = set()
        for index, row in enumerate(rows, start=1):
            key = tuple(str(row.get(field, "")).strip() for field in fields)
            if any(not str(row.get(field, "")).strip() for field in required_fields):
                raise ValueError(
                    f"Blank formal key at {contract_id} row {index}: {dict(zip(fields, key))}"
                )
            if key in seen:
                raise ValueError(
                    f"Duplicate formal key at {contract_id} row {index}: {dict(zip(fields, key))}"
                )
            seen.add(key)

    def validate_table_key_schema(
        self,
        contract_id: str,
        columns: tuple[str, ...] | list[str],
        rows: list[dict[str, object]],
    ) -> None:
        """Require declared primary-key fields before validating in-memory rows."""
        contract = self.artifact(contract_id)
        fields = self.key_fields(contract.primary_key_id)
        missing = sorted(set(fields) - set(columns))
        duplicate_columns = sorted(
            {column for column in columns if list(columns).count(column) > 1}
        )
        if missing or duplicate_columns:
            raise ValueError(
                f"Formal key schema failure for {contract_id}: "
                f"missing={missing};duplicate_columns={duplicate_columns}"
            )
        self.validate_rows(contract_id, rows)

    def validate_tsv_key_schema(self, contract_id: str, path: Path) -> int:
        """Validate a potentially large TSV primary key without loading it into memory."""
        contract = self.artifact(contract_id)
        requirements = self.key_requirements(contract.primary_key_id)
        fields = tuple(field for field, _ in requirements)
        required_fields = {field for field, requirement in requirements if requirement == "true"}
        path = Path(path)
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not reader.fieldnames:
                raise ValueError(f"Formal key schema failure for {contract_id}: empty header")
            self.validate_table_key_schema(contract_id, reader.fieldnames, [])
            seen: set[tuple[str, ...]] = set()
            row_count = 0
            for row_count, row in enumerate(reader, start=1):
                key = tuple(str(row.get(field, "")).strip() for field in fields)
                if any(not str(row.get(field, "")).strip() for field in required_fields):
                    raise ValueError(
                        f"Blank formal key at {contract_id} row {row_count}: "
                        f"{dict(zip(fields, key))}"
                    )
                if key in seen:
                    raise ValueError(
                        f"Duplicate formal key at {contract_id} row {row_count}: "
                        f"{dict(zip(fields, key))}"
                    )
                seen.add(key)
        return row_count

    def registered_fields(self) -> frozenset[str]:
        """Return every field admitted by the approved human-readable dictionary."""
        return frozenset(row["field_name"] for row in self.field_rows)

    def validate_declared_columns(
        self,
        columns: tuple[str, ...] | list[str],
        *,
        label: str,
    ) -> None:
        """Fail when a formal table invents an unregistered output column."""
        duplicates = sorted({column for column in columns if columns.count(column) > 1})
        unregistered = sorted(set(columns) - self.registered_fields())
        if duplicates or unregistered:
            raise ValueError(
                f"Formal column contract failure for {label}: "
                f"duplicates={duplicates};unregistered={unregistered}"
            )

    def source_extension_fields(self, source_id: str) -> tuple[str, ...]:
        """Return explicitly registered source-specific fields from the shared dictionary."""
        logical_entities = {
            "Fusion": {"fusion_event", "fusion_transcript"},
            "Editing": {"editing_event"},
            "SNV": {"variant", "protein_event"},
            "INDEL": {"variant", "protein_event"},
            "Splicing": {"splicing_event", "splice_event"},
            "TAA": {"taa_event", "isoform_event"},
        }
        if source_id not in logical_entities:
            raise ValueError(f"Unsupported source extension scope: {source_id}")
        allowed_entities = logical_entities[source_id]
        return tuple(
            row["field_name"]
            for row in self.field_rows
            if row["logical_entity"] in allowed_entities
        )
