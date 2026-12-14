# Biological logic | Gene fusions | S1 Event and transcript interpretation
# Map the two partner genes to reviewed localization terms independently.
# Retain the partner identity and any missing annotation.
# Localization of a parental protein does not show where the reconstructed fusion
# protein resides.

"""Annotate both partner genes with frozen reviewed-human localization data.

Localization remains a gene-level annotation. It does not establish the
localization of a fusion protein, HLA presentation or immunogenicity.
"""

from __future__ import annotations

from collections import defaultdict
from datetime import date

# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Fusion"
REQUIRED_LOCALIZATION_COLUMNS = (
    "gene_symbol",
    "uniprot_accession",
    "localization_term",
    "annotation_source",
    "annotation_version",
    "annotation_evidence",
    "annotation_scope",
    "retrieval_date",
)
# =============================================================================

LOCATION_COLUMNS = (
    "source_id",
    "gene_symbol",
    "event_id",
    "uniprot_accession",
    "protein_name",
    "localization_term",
    "annotation_source",
    "annotation_version",
    "annotation_evidence",
    "annotation_scope",
    "retrieval_date",
    "subcellular_location_status",
)


def index_gene_localizations(
    rows: list[dict[str, str]],
) -> tuple[dict[str, list[dict[str, str]]], dict[str, str]]:
    """Validate and index the frozen gene-level localization resource."""
    if not rows:
        raise ValueError("Subcellular-location resource is empty")
    missing = sorted(column for column in REQUIRED_LOCALIZATION_COLUMNS if column not in rows[0])
    if missing:
        raise ValueError(f"Subcellular-location resource is missing required fields: {missing}")

    index: dict[str, list[dict[str, str]]] = defaultdict(list)
    seen: set[tuple[str, ...]] = set()
    for row_number, raw_row in enumerate(rows, start=2):
        row = {key: str(value).strip() for key, value in raw_row.items()}
        blank = [column for column in REQUIRED_LOCALIZATION_COLUMNS if not row.get(column)]
        if blank:
            raise ValueError(
                f"Blank required subcellular-location fields at row {row_number}: {blank}"
            )
        if row["annotation_scope"] != "reviewed_gene_level":
            raise ValueError(
                "Subcellular-location annotation_scope must be "
                f"reviewed_gene_level at row {row_number}: "
                f"{row['annotation_scope']}"
            )
        try:
            parsed_date = date.fromisoformat(row["retrieval_date"])
        except ValueError as error:
            raise ValueError(
                "Invalid subcellular-location retrieval_date at "
                f"row {row_number}: {row['retrieval_date']}"
            ) from error
        if parsed_date.isoformat() != row["retrieval_date"]:
            raise ValueError(
                "Non-canonical subcellular-location retrieval_date at "
                f"row {row_number}: {row['retrieval_date']}"
            )
        key = tuple(
            row[field]
            for field in (
                "gene_symbol",
                "uniprot_accession",
                "localization_term",
                "annotation_source",
                "annotation_version",
            )
        )
        if key in seen:
            raise ValueError(
                "Duplicate gene-accession-location annotation in frozen resource "
                f"at row {row_number}: {key}"
            )
        seen.add(key)
        index[row["gene_symbol"].upper()].append(row)

    metadata = {}
    for field in ("annotation_source", "annotation_version", "retrieval_date"):
        values = sorted({row[field] for gene_rows in index.values() for row in gene_rows})
        if len(values) != 1:
            raise ValueError(f"Frozen subcellular-location resource must use one {field}: {values}")
        metadata[field] = values[0]
    return dict(index), metadata


def build_event_locations(
    membership: list[dict[str, str]],
    localization_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    """Annotate both partner genes for every S0 shared/public event."""
    included = {
        row["event_id"]
        for row in membership
        if row["source_id"] == SOURCE_ID and row["frequency_gate_status"] == "included"
    }
    localization_index, metadata = index_gene_localizations(localization_rows)
    event_gene_pairs = sorted(
        {
            (row["event_id"], row[gene_field])
            for row in membership
            if row["event_id"] in included
            for gene_field in ("gene_symbol_5prime", "gene_symbol_3prime")
        }
    )
    locations: list[dict[str, object]] = []
    for event_id, gene_symbol in event_gene_pairs:
        annotations = localization_index.get(str(gene_symbol).upper(), [])
        if not annotations:
            annotations = [
                {
                    "uniprot_accession": "not_available",
                    "protein_name": "not_available",
                    "localization_term": "not_annotated",
                    "annotation_source": metadata["annotation_source"],
                    "annotation_version": metadata["annotation_version"],
                    "annotation_evidence": "not_annotated_in_frozen_resource",
                    "annotation_scope": "gene_level_not_event_specific",
                    "retrieval_date": metadata["retrieval_date"],
                }
            ]
        for annotation in annotations:
            locations.append(
                {
                    "source_id": SOURCE_ID,
                    "gene_symbol": gene_symbol,
                    "event_id": event_id,
                    **{
                        field: annotation.get(field, "")
                        for field in (
                            "uniprot_accession",
                            "protein_name",
                            "localization_term",
                            "annotation_source",
                            "annotation_version",
                            "annotation_evidence",
                            "annotation_scope",
                            "retrieval_date",
                        )
                    },
                    "subcellular_location_status": (
                        "annotated"
                        if annotation.get("localization_term") != "not_annotated"
                        else "not_annotated_in_frozen_resource"
                    ),
                }
            )
    locations.sort(
        key=lambda row: tuple(
            str(row[field])
            for field in (
                "event_id",
                "gene_symbol",
                "uniprot_accession",
                "localization_term",
            )
        )
    )
    return locations
