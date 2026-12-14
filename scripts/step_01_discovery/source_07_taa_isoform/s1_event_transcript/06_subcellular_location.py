# Biological logic | Tumor-associated isoforms | S1 Event and transcript interpretation
# Attach reviewed subcellular localization terms by the parent gene of the expression event.
# Preserve multiple terms and the absence of a match.
# Gene-level localization cannot establish surface localization of the selected isoform and does
# not decide transcript admission.

"""Build the TAA S1 frozen gene-level localization sidecar.

This annotation is review metadata only. It does not establish localization of
the selected transcript isoform, surface accessibility, HLA presentation, or
immunogenicity.
"""

from __future__ import annotations

from collections import defaultdict
from datetime import date


SOURCE_ID = "TAA"
LOCALIZATION_RESOURCE_COLUMNS = (
    "gene_symbol",
    "uniprot_accession",
    "protein_name",
    "localization_term",
    "annotation_source",
    "annotation_version",
    "annotation_evidence",
    "annotation_scope",
    "retrieval_date",
)
LOCATION_COLUMNS = (
    "source_id",
    "event_id",
    "gene_symbol",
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
    """Validate and index one frozen reviewed-human localization resource."""
    if not rows:
        raise ValueError("TAA subcellular-location resource is empty")
    observed = tuple(rows[0])
    if observed != LOCALIZATION_RESOURCE_COLUMNS or any(tuple(row) != observed for row in rows):
        raise ValueError(
            "Exact TAA subcellular-location resource schema mismatch: "
            f"observed={observed};expected={LOCALIZATION_RESOURCE_COLUMNS}"
        )

    index: dict[str, list[dict[str, str]]] = defaultdict(list)
    seen: set[tuple[str, ...]] = set()
    for row_number, raw_row in enumerate(rows, start=2):
        row = {key: str(value).strip() for key, value in raw_row.items()}
        blank = [field for field in LOCALIZATION_RESOURCE_COLUMNS if not row[field]]
        if blank:
            raise ValueError(f"Blank TAA localization resource fields at row {row_number}: {blank}")
        if row["annotation_scope"] != "reviewed_gene_level":
            raise ValueError(
                f"TAA localization annotation_scope must be reviewed_gene_level at row {row_number}"
            )
        if (
            row["uniprot_accession"] == "not_available"
            or row["localization_term"] == "not_annotated"
        ):
            raise ValueError(
                "TAA localization fallback sentinels are forbidden in the frozen "
                f"reviewed resource at row {row_number}"
            )
        try:
            parsed_date = date.fromisoformat(row["retrieval_date"])
        except ValueError as error:
            raise ValueError(
                "Invalid TAA localization retrieval_date at row "
                f"{row_number}: {row['retrieval_date']}"
            ) from error
        if parsed_date.isoformat() != row["retrieval_date"]:
            raise ValueError(
                "Non-canonical TAA localization retrieval_date at row "
                f"{row_number}: {row['retrieval_date']}"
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
                f"Duplicate TAA gene-accession-location annotation at row {row_number}: {key}"
            )
        seen.add(key)
        index[row["gene_symbol"].upper()].append(row)

    metadata: dict[str, str] = {}
    for field in ("annotation_source", "annotation_version", "retrieval_date"):
        values = sorted({row[field] for gene_rows in index.values() for row in gene_rows})
        if len(values) != 1:
            raise ValueError(f"TAA localization resource must use one {field}: {values}")
        metadata[field] = values[0]
    return dict(index), metadata


def build_event_locations(
    master_rows: list[dict[str, object]],
    localization_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    """Attach gene-level reviewed annotations to each TAA source event."""
    localization_index, metadata = index_gene_localizations(localization_rows)
    event_genes: dict[tuple[str, str], str] = {}
    for row in master_rows:
        if row["transcript_selection"] != "source_transcript":
            continue
        source_id = str(row["source_id"])
        event_id = str(row["event_id"])
        gene_symbol = str(row["gene_symbol"])
        if source_id != SOURCE_ID or not event_id or not gene_symbol:
            raise ValueError("Invalid TAA source-event identity for localization")
        key = (source_id, event_id)
        previous = event_genes.setdefault(key, gene_symbol)
        if previous != gene_symbol:
            raise ValueError(
                f"TAA event has conflicting localization genes: {key}: {previous} != {gene_symbol}"
            )
    if not event_genes:
        raise ValueError("TAA S1 has no resolved source events for localization")

    locations: list[dict[str, object]] = []
    for (source_id, event_id), gene_symbol in sorted(event_genes.items()):
        annotations = localization_index.get(gene_symbol.upper(), [])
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
            term = str(annotation["localization_term"])
            locations.append(
                {
                    "source_id": source_id,
                    "event_id": event_id,
                    "gene_symbol": gene_symbol,
                    "uniprot_accession": annotation["uniprot_accession"],
                    "protein_name": annotation["protein_name"],
                    "localization_term": term,
                    "annotation_source": annotation["annotation_source"],
                    "annotation_version": annotation["annotation_version"],
                    "annotation_evidence": annotation["annotation_evidence"],
                    "annotation_scope": annotation["annotation_scope"],
                    "retrieval_date": annotation["retrieval_date"],
                    "subcellular_location_status": (
                        "annotated"
                        if term != "not_annotated"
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
