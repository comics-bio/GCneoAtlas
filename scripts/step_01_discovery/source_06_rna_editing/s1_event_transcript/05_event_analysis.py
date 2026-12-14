# Biological logic | RNA editing | S1 Event and transcript interpretation
# Evaluate each candidate site–transcript mapping for a validated missense consequence and
# carrier expression support.
# Preserve rejected projections and their reasons.
# Multiple passing transcripts for one genomic site remain separate models of one
# recurrent event.

"""Assemble Editing S1 event-transcript, audit, mapping and QC tables."""

from __future__ import annotations

from collections import defaultdict
from datetime import date
import importlib
from pathlib import Path
from typing import Mapping

STAGE_ROOT = Path(__file__).resolve().parent
MODELS = importlib.import_module("s1_event_transcript.02_transcript_models")
PROJECTION = importlib.import_module("s1_event_transcript.03_event_projection")
EXPRESSION = importlib.import_module("s1_event_transcript.04_expression")
for module, filename in (
    (MODELS, "02_transcript_models.py"),
    (PROJECTION, "03_event_projection.py"),
    (EXPRESSION, "04_expression.py"),
):
    if Path(module.__file__).resolve() != (STAGE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Editing S1 module for {filename}")


# =============================================================================
# Parameters
# =============================================================================
SOURCE_ID = "Editing"
STAGE_ID = "S1"
TRANSCRIPT_SELECTION = "all_overlapping_protein_coding"
TRANSCRIPT_ID_SOURCE = "GENCODE_v49"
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


def index_gene_localizations(
    rows: list[dict[str, str]],
) -> tuple[dict[str, list[dict[str, str]]], dict[str, str]]:
    """Validate and index one frozen reviewed-human gene-level resource."""
    if not rows:
        raise ValueError("Editing subcellular-location resource is empty")
    missing = sorted(column for column in REQUIRED_LOCALIZATION_COLUMNS if column not in rows[0])
    if missing:
        raise ValueError(f"Editing subcellular-location resource is missing fields: {missing}")

    index: dict[str, list[dict[str, str]]] = defaultdict(list)
    seen: set[tuple[str, ...]] = set()
    for row_number, raw_row in enumerate(rows, start=2):
        row = {key: str(value).strip() for key, value in raw_row.items()}
        blank = [column for column in REQUIRED_LOCALIZATION_COLUMNS if not row.get(column)]
        if blank:
            raise ValueError(
                f"Blank Editing subcellular-location fields at row {row_number}: {blank}"
            )
        if row["annotation_scope"] != "reviewed_gene_level":
            raise ValueError(
                "Editing subcellular-location annotation_scope must be "
                f"reviewed_gene_level at row {row_number}"
            )
        try:
            parsed_date = date.fromisoformat(row["retrieval_date"])
        except ValueError as error:
            raise ValueError(
                "Invalid Editing subcellular-location retrieval_date at "
                f"row {row_number}: {row['retrieval_date']}"
            ) from error
        if parsed_date.isoformat() != row["retrieval_date"]:
            raise ValueError(
                "Non-canonical Editing subcellular-location retrieval_date at "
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
                f"Duplicate Editing gene-accession-location annotation at row {row_number}: {key}"
            )
        seen.add(key)
        index[row["gene_symbol"].upper()].append(row)

    metadata = {}
    for field in ("annotation_source", "annotation_version", "retrieval_date"):
        values = sorted({row[field] for gene_rows in index.values() for row in gene_rows})
        if len(values) != 1:
            raise ValueError(
                f"Editing subcellular-location resource must use one {field}: {values}"
            )
        metadata[field] = values[0]
    return dict(index), metadata


def build_event_locations(
    event_rows: list[dict[str, object]],
    localization_rows: list[dict[str, str]],
) -> list[dict[str, object]]:
    """Attach gene-level reviewed localization to each formal Editing event."""
    localization_index, metadata = index_gene_localizations(localization_rows)
    identities: dict[str, tuple[str, str, str]] = {}
    for row in event_rows:
        event_id = str(row["event_id"])
        identity = (
            str(row["editing_site_id"]),
            str(row["gene_id"]),
            str(row["gene_symbol"]),
        )
        existing = identities.setdefault(event_id, identity)
        if existing != identity:
            raise ValueError(
                "Editing event has conflicting site/gene localization lineage: "
                f"{event_id}: {existing} != {identity}"
            )

    locations: list[dict[str, object]] = []
    for event_id, (editing_site_id, gene_id, gene_symbol) in sorted(identities.items()):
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
            localization_term = str(annotation["localization_term"])
            locations.append(
                {
                    "source_id": SOURCE_ID,
                    "editing_site_id": editing_site_id,
                    "event_id": event_id,
                    "gene_id": gene_id,
                    "gene_symbol": gene_symbol,
                    "uniprot_accession": annotation["uniprot_accession"],
                    "protein_name": str(annotation.get("protein_name", "")).strip()
                    or "not_available",
                    "localization_term": localization_term,
                    "annotation_source": annotation["annotation_source"],
                    "annotation_version": annotation["annotation_version"],
                    "annotation_evidence": annotation["annotation_evidence"],
                    "annotation_scope": annotation["annotation_scope"],
                    "retrieval_date": annotation["retrieval_date"],
                    "subcellular_location_status": (
                        "annotated"
                        if localization_term != "not_annotated"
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


def build_s1_tables(
    admitted: dict[str, object],
    models: list[object],
    model_audit: list[dict[str, object]],
    localization_rows: list[dict[str, str]],
    rsem_root: Path | Mapping[str, Path],
    expression_min: float,
    recurrent_fraction: float,
    model_audit_columns: tuple[str, ...],
    *,
    allow_empty: bool = False,
) -> dict[str, list[dict[str, object]]]:
    """Build formal S1 event, localization, audit, mapping and QC tables."""
    included_sites: set[str] = admitted["included_sites"]
    frequency_by_site: dict[str, dict[str, str]] = admitted["frequency_by_site"]
    representative: dict[str, dict[str, str]] = admitted["representative"]
    samples_by_site: dict[str, set[str]] = admitted["samples_by_site"]

    model_ids = [model.transcript_id for model in models]
    if len(model_ids) != len(set(model_ids)):
        raise ValueError("Duplicate versioned transcript models are forbidden")
    audit_ids = [str(row.get("transcript_id", "")) for row in model_audit]
    if any(not value for value in audit_ids) or len(audit_ids) != len(set(audit_ids)):
        raise ValueError("Blank or duplicate transcript model audit identity")

    model_audit_rows = [
        {
            "source_id": SOURCE_ID,
            **{
                field: row.get(field, "")
                for field in model_audit_columns
                if field not in {"source_id", "transcript_model_status"}
            },
            "transcript_model_status": row["status"],
        }
        for row in model_audit
    ]
    rsem_cache: dict[str, dict[str, float]] = {}
    stable_cache: dict[str, dict[str, float | None]] = {}
    event_rows: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []
    maps: list[dict[str, object]] = []
    seen_event_transcript: set[tuple[str, str]] = set()

    for site_id in sorted(representative):
        source_row = representative[site_id]
        gene = str(source_row.get("Gene.gencodeV49") or source_row.get("gene_symbol"))
        chromosome = MODELS.canonical_grch38_contig(source_row["chromosome"])
        position = int(source_row["position_1based"])
        matching = [
            model
            for model in models
            if model.gene_symbol == gene
            and model.gene_id == source_row["gene_id"]
            and model.strand == source_row["strand"]
            and model.chromosome == chromosome
            and any(start <= position <= end for start, end in model.cds_segments)
        ]
        if not matching:
            audit_rows.append(
                {
                    "source_id": SOURCE_ID,
                    "event_id": f"unresolved:{site_id}",
                    "editing_site_id": site_id,
                    "transcript_id_source": TRANSCRIPT_ID_SOURCE,
                    "transcript_id": "not_resolved",
                    "transcript_selection": TRANSCRIPT_SELECTION,
                    "qc_status": "excluded",
                    "qc_reason": "no_overlapping_protein_coding_cds",
                }
            )
            continue

        for model in matching:
            projection = PROJECTION.project_event_to_cds(source_row, model)
            if projection["qc_status"] == "pass" and projection["event_id"] != site_id:
                raise ValueError(f"S0/S1 genomic site identity mismatch: {site_id}")
            expression = EXPRESSION.summarize_expression(
                model.transcript_id,
                samples_by_site[site_id],
                rsem_root,
                expression_min,
                recurrent_fraction,
                rsem_cache,
                stable_cache,
            )
            status = str(projection["qc_status"])
            reason = str(projection["qc_reason"])
            if status == "pass" and not expression["expression_supported"]:
                status = "excluded"
                reason = "transcript_not_expressed_in_event_carriers"
            audit_rows.append(
                {
                    "source_id": SOURCE_ID,
                    "event_id": str(projection.get("event_id") or f"unresolved:{site_id}"),
                    "editing_site_id": site_id,
                    "transcript_id_source": TRANSCRIPT_ID_SOURCE,
                    "transcript_id": model.transcript_id,
                    "transcript_selection": TRANSCRIPT_SELECTION,
                    "hgvsc": projection.get("hgvsc", ""),
                    "hgvsp": projection.get("hgvsp", ""),
                    "protein_change": projection.get("protein_change", ""),
                    "strand": model.strand,
                    "editing_direction_status": projection.get("editing_direction_status", ""),
                    "transcript_consequence": projection.get("transcript_consequence", ""),
                    "n_expression_evaluable": expression["n_expression_evaluable"],
                    "n_expression_tpm_resolved": expression["n_expression_tpm_resolved"],
                    "n_expression_positive": expression["n_expression_positive"],
                    "expression_threshold_tpm": expression_min,
                    "recurrently_expressed_transcript": expression[
                        "recurrently_expressed_transcript"
                    ],
                    "qc_status": status,
                    "qc_reason": reason,
                }
            )
            if status != "pass":
                continue
            frequency_row = frequency_by_site[site_id]
            event = {
                "source_id": SOURCE_ID,
                "editing_site_id": site_id,
                **{
                    field: projection[field]
                    for field in (
                        "event_id",
                        "gene_id",
                        "gene_symbol",
                        "transcript_id",
                        "protein_id",
                        "chromosome",
                        "position_1based",
                        "ref",
                        "alt",
                        "strand",
                        "editing_class",
                        "editing_direction_status",
                        "transcript_consequence",
                        "genome_build",
                        "annotation_version",
                        "coordinate_system",
                        "cds_position_1based",
                        "hgvsc",
                        "hgvsp",
                        "protein_change",
                        "academic_id",
                        "genomic_ref",
                        "genomic_alt",
                        "transcript_ref",
                        "transcript_alt",
                        "changed_aa_position_1based",
                        "wt_aa",
                        "mutant_aa",
                        "reading_frame",
                        "cds_codon_position_0based",
                    )
                },
                "transcript_selection": TRANSCRIPT_SELECTION,
                "expression_status": "expression_supported",
                "n_expression_evaluable": expression["n_expression_evaluable"],
                "n_expression_tpm_resolved": expression["n_expression_tpm_resolved"],
                "n_expression_positive": expression["n_expression_positive"],
                "expression_threshold_tpm": expression_min,
                "recurrently_expressed_transcript": expression["recurrently_expressed_transcript"],
                **{
                    field: frequency_row[field]
                    for field in (
                        "cohort_id",
                        "n_positive",
                        "n_evaluable",
                        "frequency",
                        "frequency_level",
                        "deduplication_unit",
                        "denominator_definition",
                    )
                },
            }
            key = (str(event["event_id"]), model.transcript_id)
            if key in seen_event_transcript:
                raise ValueError(
                    f"Duplicate Editing event-transcript; silent dedup forbidden: {key}"
                )
            seen_event_transcript.add(key)
            event_rows.append(event)
            maps.append(
                {
                    "source_id": SOURCE_ID,
                    "editing_site_id": site_id,
                    "event_id": event["event_id"],
                    "transcript_id": model.transcript_id,
                }
            )

    passed_sites = {str(row["editing_site_id"]) for row in event_rows}
    failed_sites = included_sites - passed_sites
    explicitly_audited_failed_sites = {
        str(row["editing_site_id"]) for row in audit_rows if str(row["qc_status"]) != "pass"
    }
    event_transcripts = {str(row["transcript_id"]) for row in event_rows}
    exact_reference_transcripts = {
        model.transcript_id
        for model in models
        if model.transcript_id in event_transcripts
        and "exact_translation_match" in model.wt_reference_translation_status
    }
    event_locations = build_event_locations(event_rows, localization_rows)
    located_events = {str(row["event_id"]) for row in event_locations}
    expected_events = {str(row["event_id"]) for row in event_rows}
    annotated_events = {
        str(row["event_id"])
        for row in event_locations
        if row["subcellular_location_status"] == "annotated"
    }
    qc = [
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "admitted_site_count" if allow_empty else "admitted_site_nonempty",
            "status": "pass" if included_sites or allow_empty else "fail",
            "observed_value": len(included_sites),
            "detail": (
                "Number of editing sites admitted to transcript projection"
                if allow_empty
                else "S1 requires at least one S0 frequency-admitted editing site"
            ),
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "event_transcript_count" if allow_empty else "event_transcript_nonempty",
            "status": "pass" if event_rows or allow_empty else "fail",
            "observed_value": len(event_rows),
            "detail": (
                "Number of event-transcript relations passing S1"
                if allow_empty
                else "formal cohort S1 cannot complete with zero event-transcript relations"
            ),
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "site_partition_closure",
            "status": (
                "pass"
                if passed_sites | failed_sites == included_sites
                and not passed_sites & failed_sites
                and failed_sites <= explicitly_audited_failed_sites
                else "fail"
            ),
            "observed_value": (
                f"input={len(included_sites)};pass={len(passed_sites)};"
                f"fail={len(failed_sites)};"
                f"audited_fail={len(explicitly_audited_failed_sites)}"
            ),
            "detail": (
                "every admitted site has at least one formal event or is represented "
                "by explicit transcript audit failures"
            ),
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "event_id_structured",
            "status": (
                "pass"
                if (event_rows or allow_empty)
                and all(
                    row["event_id"] == row["editing_site_id"] == PROJECTION.format_event_id(row)
                    for row in event_rows
                )
                else "fail"
            ),
            "observed_value": len(event_rows),
            "detail": "event IDs are generated from projection fields",
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "event_transcript_unique",
            "status": ("pass" if len(event_rows) == len(seen_event_transcript) else "fail"),
            "observed_value": len(event_rows),
            "detail": "one row per event and versioned transcript",
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "reference_protein_exact",
            "status": (
                "pass"
                if (event_rows or allow_empty) and event_transcripts == exact_reference_transcripts
                else "fail"
            ),
            "observed_value": len(event_transcripts),
            "detail": (
                "every admitted event transcript has exact same-version GENCODE "
                "CDS-to-protein closure"
            ),
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "subcellular_location_event_complete",
            "status": "pass" if located_events == expected_events else "fail",
            "observed_value": (
                f"located_events={len(located_events)};expected_events={len(expected_events)}"
            ),
            "detail": (
                "every formal Editing event has reviewed gene-level localization "
                "evidence or an explicit not_annotated row"
            ),
        },
        {
            "source_id": SOURCE_ID,
            "stage_id": STAGE_ID,
            "check_id": "subcellular_location_gene_coverage",
            "status": "pass" if annotated_events == expected_events else "warn",
            "observed_value": (
                f"annotated_events={len(annotated_events)};expected_events={len(expected_events)}"
            ),
            "detail": (
                "reviewed gene-level annotation coverage; this does not establish "
                "edited-protein localization or surface accessibility"
            ),
        },
    ]
    if len(maps) != len(event_rows):
        raise ValueError("Editing S1 event-site map does not close to event rows")
    if any(row["status"] == "fail" for row in qc):
        raise RuntimeError("Editing S1 blocking QC failed")
    return {
        "event_transcript": event_rows,
        "transcript_audit": audit_rows,
        "event_site_map": maps,
        "event_subcellular_location": event_locations,
        "s1_qc": qc,
        "transcript_model_audit": model_audit_rows,
        "rsem_samples": sorted(rsem_cache),
    }
