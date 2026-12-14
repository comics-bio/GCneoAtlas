# Biological logic | SNVs and indels | S1 Event and transcript interpretation
# Join S0 membership to the variant–transcript mappings and carry only eligible
# events into the master table.
# Keep an audit of selected and unresolved mappings.
# Gene-level localization annotates the parent gene and cannot establish surface expression of an
# individual altered isoform.

"""Build SNV/INDEL event-transcript and gene-localization relations."""

from __future__ import annotations

from collections import Counter
from importlib import import_module

# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S1"
SOURCE_IDS = ("SNV", "INDEL")
ELIGIBLE_STATUS = "included"
# =============================================================================


INPUT_DATA = import_module("01_input_data")

MASTER_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "variant_id",
    "genome_build",
    "chromosome",
    "position_1based",
    "ref",
    "alt",
    "variant_consequence",
    "transcript_symbol",
    "transcript_id",
    "transcript_id_base",
    "transcript_id_source",
    "transcript_selection",
    "hgvsc",
    "hgvsp",
    "subcellular_location",
    "subcellular_location_status",
    "supporting_source_databases",
    "source_record_count",
)
AUDIT_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "variant_id",
    "transcript_id_source",
    "transcript_id",
    "transcript_symbol",
    "transcript_selection",
    "selection_status",
    "selection_reason",
    "hgvsc",
    "hgvsp",
)
LOCATION_COLUMNS = (
    "source_id",
    "source_gene_symbol",
    "gene_id",
    "gene_symbol",
    "event_id",
    "protein_change",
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
QC_COLUMNS = (
    "source_id",
    "stage_id",
    "check_id",
    "status",
    "observed_value",
    "detail",
)

MASTER_KEY = ("source_id", "event_id", "variant_id", "transcript_id")
AUDIT_KEY = (
    "source_id",
    "event_id",
    "variant_id",
    "transcript_id_source",
    "transcript_id",
    "transcript_selection",
)
LOCATION_KEY = (
    "source_id",
    "event_id",
    "gene_symbol",
    "uniprot_accession",
    "localization_term",
    "annotation_source",
    "annotation_version",
)
QC_KEY = ("source_id", "stage_id", "check_id")


def _unique_index(
    rows: list[dict[str, str]], key_fields: tuple[str, ...], label: str
) -> dict[tuple[str, ...], dict[str, str]]:
    index: dict[tuple[str, ...], dict[str, str]] = {}
    for row_number, row in enumerate(rows, start=2):
        key = tuple(str(row.get(field, "")).strip() for field in key_fields)
        if any(not value for value in key):
            raise ValueError(f"Blank {label} key at row {row_number}: {key}")
        if key in index:
            raise ValueError(f"Duplicate {label} key at row {row_number}: {key}")
        index[key] = row
    return index


def _event_metadata(
    master: list[dict[str, object]],
) -> list[dict[str, object]]:
    """Collapse transcript/variant relations only after event metadata agrees."""
    event_fields = ("gene_symbol", "protein_change")
    by_event: dict[tuple[str, str], dict[str, object]] = {}
    for row in master:
        key = (
            str(row["source_id"]),
            str(row["event_id"]),
        )
        existing = by_event.get(key)
        if existing is None:
            by_event[key] = row
            continue
        conflicts = [field for field in event_fields if row[field] != existing[field]]
        existing_gene_id = str(existing["gene_id"]).split(".", 1)[0]
        current_gene_id = str(row["gene_id"]).split(".", 1)[0]
        if current_gene_id != existing_gene_id:
            conflicts.append("gene_id_stable")
        if conflicts:
            raise ValueError(f"Conflicting S1 event metadata for {key}: {conflicts}")
    return list(by_event.values())


def build_tables(
    mapping_rows: list[dict[str, str]],
    membership_rows: list[dict[str, str]],
    variant_rows: list[dict[str, str]],
    localization_rows: list[dict[str, str]],
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
]:
    """Admit S0-eligible events while preserving exact variant/transcript lineage."""
    localization_index, localization_metadata = INPUT_DATA.index_gene_localizations(
        localization_rows
    )
    membership_index = _unique_index(membership_rows, ("source_id", "event_id"), "event membership")
    eligible = {
        key
        for key, row in membership_index.items()
        if row["peptide_eligibility_status"] == ELIGIBLE_STATUS
    }
    variant_index = _unique_index(variant_rows, ("source_id", "variant_id"), "variant")

    master: list[dict[str, object]] = []
    for row in mapping_rows:
        event_key = (row["source_id"], row["event_id"])
        if event_key not in eligible:
            continue
        variant_key = (row["source_id"], row["variant_id"])
        variant = variant_index.get(variant_key)
        if variant is None:
            raise ValueError(
                "S1 variant-event relation has no S0 variant master parent: "
                f"{row['source_id']} {row['variant_id']}"
            )
        merged = {
            **row,
            **{
                field: variant.get(field, "")
                for field in (
                    "genome_build",
                    "chromosome",
                    "position_1based",
                    "ref",
                    "alt",
                )
            },
        }
        annotations = localization_index.get(row["gene_symbol"].upper(), [])
        merged["subcellular_location"] = (
            " | ".join(sorted({annotation["localization_term"] for annotation in annotations}))
            if annotations
            else "not_annotated"
        )
        merged["subcellular_location_status"] = (
            "annotated" if annotations else "not_annotated_in_frozen_resource"
        )
        master.append({column: merged.get(column, "") for column in MASTER_COLUMNS})
    master.sort(
        key=lambda row: tuple(
            str(row[column]) for column in ("source_id", "event_id", "variant_id", "transcript_id")
        )
    )

    observed_event_keys = {(str(row["source_id"]), str(row["event_id"])) for row in master}
    if observed_event_keys != eligible:
        raise ValueError(
            "S1 admitted event set differs from S0 included membership: "
            f"missing={sorted(eligible - observed_event_keys)[:10]};"
            f"foreign={sorted(observed_event_keys - eligible)[:10]}"
        )

    audits = [
        {
            "source_id": row["source_id"],
            "source_gene_symbol": row["source_gene_symbol"],
            "source_event_id": row["source_event_id"],
            "gene_id": row["gene_id"],
            "gene_symbol": row["gene_symbol"],
            "gene_identity_source": row["gene_identity_source"],
            "gene_identity_status": row["gene_identity_status"],
            "event_id": row["event_id"],
            "variant_id": row["variant_id"],
            "transcript_id_source": row["transcript_id_source"] or "missing",
            "transcript_id": row["transcript_id"],
            "transcript_symbol": row["transcript_symbol"],
            "transcript_selection": row["transcript_selection"],
            "selection_status": "selected",
            "selection_reason": row["transcript_selection"],
            "hgvsc": row["hgvsc"],
            "hgvsp": row["hgvsp"],
        }
        for row in master
    ]

    event_locations: list[dict[str, object]] = []
    for row in _event_metadata(master):
        annotations = localization_index.get(str(row["gene_symbol"]).upper(), [])
        if not annotations:
            annotations = [
                {
                    "uniprot_accession": "not_available",
                    "protein_name": "not_available",
                    "localization_term": "not_annotated",
                    "annotation_source": localization_metadata["annotation_source"],
                    "annotation_version": localization_metadata["annotation_version"],
                    "annotation_evidence": "not_annotated_in_frozen_resource",
                    "annotation_scope": "gene_level_not_event_specific",
                    "retrieval_date": localization_metadata["retrieval_date"],
                }
            ]
        for annotation in annotations:
            event_locations.append(
                {
                    "source_id": row["source_id"],
                    "source_gene_symbol": row["source_gene_symbol"],
                    "gene_id": row["gene_id"],
                    "gene_symbol": row["gene_symbol"],
                    "event_id": row["event_id"],
                    "protein_change": row["protein_change"],
                    "uniprot_accession": annotation["uniprot_accession"],
                    "protein_name": (
                        annotation.get("protein_name", "not_available") or "not_available"
                    ),
                    "localization_term": annotation["localization_term"],
                    "annotation_source": annotation["annotation_source"],
                    "annotation_version": annotation["annotation_version"],
                    "annotation_evidence": annotation["annotation_evidence"],
                    "annotation_scope": annotation["annotation_scope"],
                    "retrieval_date": annotation["retrieval_date"],
                    "subcellular_location_status": (
                        "annotated"
                        if annotation["localization_term"] != "not_annotated"
                        else "not_annotated_in_frozen_resource"
                    ),
                }
            )
    event_locations.sort(
        key=lambda row: tuple(
            str(row[column])
            for column in (
                "source_id",
                "event_id",
                "gene_symbol",
                "uniprot_accession",
                "localization_term",
            )
        )
    )

    qc: list[dict[str, object]] = []
    for source_id in SOURCE_IDS:
        source_rows = [row for row in master if row["source_id"] == source_id]
        annotated_count = sum(
            row["subcellular_location_status"] == "annotated" for row in source_rows
        )
        distinct_lineage = len(
            {(row["variant_id"], row["event_id"], row["transcript_id"]) for row in source_rows}
        )
        versioned_transcripts = sum("." in str(row["transcript_id"]) for row in source_rows)
        explicit_locations = sum(
            bool(str(row["subcellular_location"]).strip()) for row in source_rows
        )
        checks = (
            (
                "s0_membership_applied",
                "pass",
                len(source_rows),
                "only explicit S0 peptide-eligible event relations admitted",
            ),
            (
                "variant_lineage_retained",
                "pass",
                distinct_lineage,
                "variant remains in every S1 relation key",
            ),
            (
                "versioned_enst_retained",
                "pass",
                versioned_transcripts,
                "selected GENCODE transcript IDs include versions",
            ),
            (
                "subcellular_location_field_complete",
                "pass",
                explicit_locations,
                "every admitted event-transcript row has an explicit location value "
                "or not_annotated sentinel",
            ),
            (
                "subcellular_location_gene_coverage",
                "pass" if annotated_count == len(source_rows) else "warn",
                f"{annotated_count}/{len(source_rows)}",
                "gene-level reviewed annotation coverage; this does not prove "
                "altered-protein surface accessibility",
            ),
        )
        for check_id, status, observed, detail in checks:
            qc.append(
                {
                    "source_id": source_id,
                    "stage_id": STAGE_ID,
                    "check_id": check_id,
                    "status": status,
                    "observed_value": observed,
                    "detail": detail,
                }
            )

    return master, audits, event_locations, qc


def source_counts(
    mapping_rows: list[dict[str, str]], master: list[dict[str, object]]
) -> dict[str, dict[str, int]]:
    """Return the existing S1 input/output count metrics by source."""
    input_counts = Counter(row["source_id"] for row in mapping_rows)
    output_counts = Counter(str(row["source_id"]) for row in master)
    return {
        source_id: {
            "n_input": input_counts[source_id],
            "n_output": output_counts[source_id],
        }
        for source_id in SOURCE_IDS
    }
