# Biological logic | Annotated splice junctions | S3 Peptide generation
# Verify the keys connecting an annotated peptide entity to its coding occurrences
# and source contexts.
# Distinct native ENSTs or positions may encode an identical peptide.
# Check for duplication only after the full occurrence identity has been specified.

"""04: Local readers and vectorized validators for formal S3 contracts."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class ArtifactContract:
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
    """Validated directory-local view of the project table/key registries."""

    def __init__(self, project_root: Path):
        from scripts.step_01_discovery.shared.table_keys import table_keys

        self.contract_rows, self.key_rows, self.field_rows = table_keys(annotated=True)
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
    def _assert_unique(
        rows: list[dict[str, str]],
        fields: tuple[str, ...],
        label: str,
    ) -> None:
        seen: set[tuple[str, ...]] = set()
        for row in rows:
            key = tuple(row.get(field, "") for field in fields)
            if any(not value for value in key):
                raise ValueError(f"Blank {label} key: {key}")
            if key in seen:
                raise ValueError(f"Duplicate {label} key: {key}")
            seen.add(key)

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

    def artifact(self, contract_id: str) -> ArtifactContract:
        matches = [row for row in self.contract_rows if row["contract_id"] == contract_id]
        if len(matches) != 1:
            raise KeyError(f"Expected one contract row for {contract_id}")
        return ArtifactContract(
            **{field: matches[0][field] for field in ArtifactContract.__annotations__}
        )

    def key_requirements(self, key_id: str) -> tuple[tuple[str, str], ...]:
        rows = [row for row in self.key_rows if row["key_id"] == key_id]
        if not rows:
            raise KeyError(f"Unknown formal key: {key_id}")
        rows.sort(key=lambda row: int(row["field_ordinal"]))
        return tuple((row["field_name"], row["required"]) for row in rows)

    def validate_frame(self, contract_id: str, table: pd.DataFrame) -> None:
        """Validate required and duplicate primary keys without row dictionaries."""
        contract = self.artifact(contract_id)
        requirements = self.key_requirements(contract.primary_key_id)
        fields = [field for field, _required in requirements]
        required = [field for field, value in requirements if value == "true"]
        missing = sorted(set(required) - set(table.columns))
        if missing:
            raise ValueError(f"Formal key fields absent from {contract_id}: {missing}")
        if table.empty:
            return
        key = table.reindex(columns=fields, fill_value="").fillna("").astype(str)
        if required:
            blank = key.loc[:, required].apply(lambda column: column.str.strip().eq(""))
            if blank.any(axis=None):
                row_number = int(blank.any(axis=1).to_numpy().nonzero()[0][0]) + 1
                raise ValueError(f"Blank formal key at {contract_id} row {row_number}")
        duplicated = key.duplicated()
        if duplicated.any():
            row_number = int(duplicated.to_numpy().nonzero()[0][0]) + 1
            raise ValueError(f"Duplicate formal key at {contract_id} row {row_number}")

    def validate_rows(
        self,
        contract_id: str,
        rows: list[dict[str, object]],
    ) -> None:
        """Compatibility entrypoint for small row-list callers."""
        self.validate_frame(contract_id, pd.DataFrame(rows))

    def registered_fields(self) -> frozenset[str]:
        return frozenset(row["field_name"] for row in self.field_rows)

    def validate_declared_columns(
        self,
        columns: tuple[str, ...] | list[str],
        *,
        label: str,
    ) -> None:
        values = list(columns)
        duplicates = sorted({column for column in values if values.count(column) > 1})
        unregistered = sorted(set(values) - self.registered_fields())
        if duplicates or unregistered:
            raise ValueError(
                f"Formal column contract failure for {label}: "
                f"duplicates={duplicates};unregistered={unregistered}"
            )
