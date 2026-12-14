# Biological logic | Annotated splice junctions | S1 Event and transcript interpretation
# Build the event, projection and segment tables from the exact carrier-transcript set.
# Verify that each gene-aware event ID identifies one junction and that multiple
# native carriers remain represented.
# Missing coding information does not change the RNA event frequency.

"""06: Normalize protected S1 projection output into formal public tables."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from importlib import import_module

import pandas as pd

io = import_module("01_io")
data = import_module("03_projection_data")
compute = import_module("05_projection_compute")
format_academic_neo_sj_label = io.format_academic_neo_sj_label
projection_evidence_tier = compute.projection_evidence_tier


# ======================== PARAMETERS ========================
SOURCE_ID = "Annotated_SJ"
TRANSCRIPT_SELECTION = "shared_boundary_compatible_protein_coding_gencode_v49_transcripts"
WITHIN_EXON_TRANSCRIPT_SELECTION = (
    "same_exon_cryptic_intron_compatible_protein_coding_gencode_v49_transcripts"
)
TRANSCRIPT_ADMISSION_POLICY = "all_exact_annotated_junction_carrier_transcripts"
# ============================================================

S1_AUDIT_COLUMNS = (
    "source_id",
    "event_id",
    "transcript_id_source",
    "transcript_id",
    "transcript_selection",
    "neo_sj_id",
    "neo_sj_gene_lineage_id",
    "reconstruction_id",
    "failed_step",
    "qc_reason",
    "exclusion_detail",
    "source_record_count",
)
S1_MASTER_COLUMNS = (
    "source_id",
    "event_id",
    "gene_symbol",
    "transcript_id",
    "neo_sj_id",
    "neo_sj_gene_lineage_id",
    "reconstruction_id",
    "canonical_gene_id",
    "canonical_gene_name",
    "chromosome",
    "intron_start_1based",
    "intron_end_1based",
    "strand",
    "kwok_topology",
    "carrier_patients",
    "eligible_paired_patients",
    "positive_sample_rate",
    "positive_sample_percent",
    "hard_normal_tissue_exclusion",
    "target_organ_background_flag",
    "immune_privileged_expression_flag",
    "any_parent_tissue_not_evaluable",
    "transcript_selection",
    "topology_note",
    "n_skipped_exons",
    "academic_event_label",
    "source_record_count",
)
S1_PROJECTION_COLUMNS = (
    "source_id",
    "event_id",
    "gene_symbol",
    "transcript_id",
    "neo_sj_id",
    "neo_sj_gene_lineage_id",
    "reconstruction_id",
    "canonical_gene_id",
    "canonical_gene_name",
    "chromosome",
    "intron_start_1based",
    "intron_end_1based",
    "strand",
    "kwok_topology",
    "carrier_patients",
    "eligible_paired_patients",
    "positive_sample_rate",
    "positive_sample_percent",
    "hard_normal_tissue_exclusion",
    "target_organ_background_flag",
    "immune_privileged_expression_flag",
    "any_parent_tissue_not_evaluable",
    "projection_status",
    "projection_model",
    "projection_context",
    "junction_evidence",
    "reference_model_evidence",
    "projection_assumption",
    "full_length_observed",
    "projection_evidence_tier",
    "wt_transcript_nt",
    "mut_transcript_nt",
    "mut_junction_offset0",
    "wt_segment_trace",
    "mut_segment_trace",
)
S1_SEGMENT_COLUMNS = tuple(
    dict.fromkeys(
        (
            "source_id",
            "event_id",
            "neo_sj_id",
            "neo_sj_gene_lineage_id",
            *data.SEGMENT_PROVENANCE_COLUMNS,
        )
    )
)


def _text(value: object) -> str:
    return "" if value is None or pd.isna(value) else str(value).strip()


def _truthy(value: object) -> bool:
    text = _text(value).lower()
    if text in {"true", "1", "yes"}:
        return True
    if text in {"false", "0", "no", ""}:
        return False
    raise ValueError(f"Invalid boolean value: {value!r}")


def _transcript_selection(topology: object) -> str:
    """Describe the transcript-local admission evidence for one projection."""
    return (
        WITHIN_EXON_TRANSCRIPT_SELECTION
        if _text(topology) == "JUNC.WITHIN.EXON"
        else TRANSCRIPT_SELECTION
    )


def _integer(value: object, label: str) -> int:
    try:
        return int(str(value))
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid integer {label}: {value!r}") from error


def _unique_rows(table: pd.DataFrame, fields: Sequence[str], label: str) -> None:
    missing = sorted(set(fields) - set(table.columns))
    if missing:
        raise ValueError(f"{label} missing key fields: {missing}")
    keys = table.loc[:, list(fields)].astype(str)
    if keys.apply(lambda column: column.str.strip().eq("")).any(axis=None):
        raise ValueError(f"{label} contains blank key material: {tuple(fields)}")
    if table.duplicated(list(fields)).any():
        raise ValueError(f"{label} contains duplicate keys: {tuple(fields)}")


def event_id_from_row(row: Mapping[str, object]) -> str:
    """Build the approved gene-ID-aware, strand-aware event ID."""
    gene = _text(row.get("canonical_gene_name") or row.get("gene_symbol"))
    gene_id = _text(row.get("canonical_gene_id") or row.get("gene_id"))
    chromosome = _text(row.get("chromosome"))
    strand = _text(row.get("strand"))
    start = _integer(row.get("intron_start_1based"), "intron_start_1based")
    end = _integer(row.get("intron_end_1based"), "intron_end_1based")
    if (
        not gene
        or not gene_id
        or not chromosome
        or strand not in {"+", "-"}
        or start < 1
        or end < start
    ):
        raise ValueError("Cannot construct a valid Annotated_SJ event_id")
    return f"{gene} [{gene_id}] {chromosome}:{start}-{end} ({strand}, annotated-junction)"


def event_identity_rows(retained: pd.DataFrame) -> dict[str, dict[str, object]]:
    """Index the sealed S0 lineage rows and verify event-ID determinism."""
    required = {
        "neo_sj_gene_lineage_id",
        "neo_sj_id",
        "chromosome",
        "strand",
        "intron_start_1based",
        "intron_end_1based",
        "canonical_gene_id",
        "canonical_gene_name",
        "retained_for_s3",
    }
    missing = sorted(required - set(retained.columns))
    if missing:
        raise ValueError(f"S0 retained lineages missing columns: {missing}")
    admitted = retained.loc[retained["retained_for_s3"].map(_truthy)].copy()
    _unique_rows(admitted, ("neo_sj_gene_lineage_id",), "S0 admitted lineages")
    rows: dict[str, dict[str, object]] = {}
    event_to_lineage: dict[str, str] = {}
    for row in admitted.to_dict("records"):
        event_id = event_id_from_row(row)
        lineage = _text(row["neo_sj_gene_lineage_id"])
        prior = event_to_lineage.setdefault(event_id, lineage)
        if prior != lineage:
            raise ValueError(
                "Readable Annotated_SJ event_id is not one-to-one with the gene-aware "
                f"lineage: {event_id}"
            )
        rows[lineage] = {**row, "event_id": event_id}
    return rows


def _source_record_count(identity: Mapping[str, object]) -> int:
    """Return the audited number of registered sample-SJ source records."""
    value = _integer(identity.get("observed_sample_count"), "observed_sample_count")
    if value < 1:
        raise ValueError("S0 observed_sample_count must be positive for an admitted event")
    carriers = _integer(identity.get("carrier_patients"), "carrier_patients")
    if value < carriers:
        raise ValueError("S0 observed_sample_count cannot be smaller than carrier_patients")
    return value


def build_s1_projection_tables(
    protected_outputs: Mapping[str, pd.DataFrame],
    retained: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Publish S1 event-by-transcript projection without ORF or peptide claims."""
    identities = event_identity_rows(retained)
    topology = protected_outputs["topology_audit"].copy()
    exclusions = protected_outputs["reconstruction_exclusions"].copy()
    projection = protected_outputs["reference_projection"].copy()
    trace = protected_outputs["projection_trace"].copy()
    segments = protected_outputs["segment_provenance"].copy()

    for name, table, key in (
        ("topology", topology, ("neo_sj_gene_lineage_id", "transcript_id")),
        ("projection", projection, ("reconstruction_id",)),
        ("projection trace", trace, ("reconstruction_id",)),
        (
            "segment provenance",
            segments,
            ("reconstruction_id", "sequence_role", "segment_index_1based"),
        ),
    ):
        if not table.empty:
            _unique_rows(table, key, f"protected {name}")

    projection_bundle = projection.merge(
        trace,
        on=("reconstruction_id", "neo_sj_gene_lineage_id", "transcript_id", "strand"),
        how="inner",
        validate="one_to_one",
        suffixes=("", "_trace"),
    )
    if len(projection_bundle) != len(projection) or len(projection_bundle) != len(trace):
        raise ValueError("S1 projection and full transcript trace keys are not closed")
    topology_by_key = {
        (str(row["neo_sj_gene_lineage_id"]), str(row["transcript_id"])): row
        for row in topology.to_dict("records")
    }

    master_rows: list[dict[str, object]] = []
    projection_rows: list[dict[str, object]] = []
    for row in projection_bundle.to_dict("records"):
        lineage = _text(row["neo_sj_gene_lineage_id"])
        identity = identities.get(lineage)
        if identity is None:
            raise ValueError(f"S1 projection has no sealed S0 parent: {lineage}")
        transcript_key = (lineage, _text(row["transcript_id"]))
        topo = topology_by_key.get(transcript_key)
        if topo is None:
            raise ValueError(f"S1 projection has no topology parent: {transcript_key}")
        common = {
            "source_id": SOURCE_ID,
            "event_id": identity["event_id"],
            "gene_symbol": identity["canonical_gene_name"],
            "transcript_id": row["transcript_id"],
            "neo_sj_id": identity["neo_sj_id"],
            "neo_sj_gene_lineage_id": lineage,
            "reconstruction_id": row["reconstruction_id"],
            "canonical_gene_id": identity["canonical_gene_id"],
            "canonical_gene_name": identity["canonical_gene_name"],
            "chromosome": identity["chromosome"],
            "intron_start_1based": identity["intron_start_1based"],
            "intron_end_1based": identity["intron_end_1based"],
            "strand": identity["strand"],
            "kwok_topology": row["kwok_topology"],
            **{
                field: identity.get(field, "")
                for field in (
                    "carrier_patients",
                    "eligible_paired_patients",
                    "positive_sample_rate",
                    "positive_sample_percent",
                    "hard_normal_tissue_exclusion",
                    "target_organ_background_flag",
                    "immune_privileged_expression_flag",
                    "any_parent_tissue_not_evaluable",
                )
            },
        }
        master_rows.append(
            {
                **common,
                "transcript_selection": topo["transcript_selection"],
                "topology_note": topo["topology_note"],
                "n_skipped_exons": topo["n_skipped_exons"],
                "academic_event_label": format_academic_neo_sj_label(
                    str(identity["canonical_gene_name"]),
                    str(identity["chromosome"]),
                    int(identity["intron_start_1based"]),
                    int(identity["intron_end_1based"]),
                    str(identity["strand"]),
                    (str(row["kwok_topology"]),),
                ),
                "source_record_count": _source_record_count(identity),
            }
        )
        projection_rows.append(
            {
                **common,
                **{
                    field: row[field]
                    for field in (
                        "projection_status",
                        "projection_model",
                        "projection_context",
                        "junction_evidence",
                        "reference_model_evidence",
                        "projection_assumption",
                        "full_length_observed",
                        "wt_transcript_nt",
                        "mut_transcript_nt",
                        "mut_junction_offset0",
                        "wt_segment_trace",
                        "mut_segment_trace",
                    )
                },
                "projection_evidence_tier": projection_evidence_tier(str(row["kwok_topology"])),
            }
        )

    audit_rows: list[dict[str, object]] = []
    for row in exclusions.to_dict("records"):
        lineage = _text(row["neo_sj_gene_lineage_id"])
        identity = identities.get(lineage)
        if identity is None:
            raise ValueError(f"S1 exclusion has no sealed S0 parent: {lineage}")
        transcript_id = _text(row.get("transcript_id")) or "event_level"
        audit_rows.append(
            {
                "source_id": SOURCE_ID,
                "event_id": identity["event_id"],
                "transcript_id_source": transcript_id,
                "transcript_id": transcript_id,
                "transcript_selection": TRANSCRIPT_ADMISSION_POLICY,
                "neo_sj_id": identity["neo_sj_id"],
                "neo_sj_gene_lineage_id": lineage,
                "reconstruction_id": row.get("reconstruction_id", ""),
                "failed_step": "transcript_projection",
                "qc_reason": row["exclusion_reason"],
                "exclusion_detail": row["exclusion_detail"],
                "source_record_count": _source_record_count(identity),
            }
        )

    reconstruction_parent = {_text(row["reconstruction_id"]): row for row in projection_rows}
    segment_rows: list[dict[str, object]] = []
    for row in segments.to_dict("records"):
        parent = reconstruction_parent.get(_text(row["reconstruction_id"]))
        if parent is None:
            raise ValueError("S1 segment provenance has no admitted projection parent")
        segment_rows.append(
            {
                "source_id": SOURCE_ID,
                "event_id": parent["event_id"],
                "neo_sj_id": parent["neo_sj_id"],
                "neo_sj_gene_lineage_id": parent["neo_sj_gene_lineage_id"],
                **row,
            }
        )

    master = pd.DataFrame(master_rows, columns=S1_MASTER_COLUMNS)
    projection_master = pd.DataFrame(projection_rows, columns=S1_PROJECTION_COLUMNS)
    audit = pd.DataFrame(audit_rows, columns=S1_AUDIT_COLUMNS)
    segment_map = pd.DataFrame(segment_rows, columns=S1_SEGMENT_COLUMNS)
    for label, table in (
        ("S1 event-transcript master", master),
        ("S1 projection master", projection_master),
    ):
        if not table.empty:
            _unique_rows(
                table,
                ("source_id", "event_id", "reconstruction_id"),
                label,
            )
    accepted = set(projection_master.get("reconstruction_id", pd.Series(dtype=str)).astype(str))
    segment_parents = set(segment_map.get("reconstruction_id", pd.Series(dtype=str)).astype(str))
    orphan_segments = segment_parents - accepted
    if orphan_segments:
        raise ValueError(
            f"S1 segment provenance contains orphan parents: {sorted(orphan_segments)[:5]}"
        )
    qc = pd.DataFrame(
        [
            {
                "source_id": SOURCE_ID,
                "stage_id": "S1",
                "check_id": "projection_relations_closed",
                "status": "pass",
                "observed_value": len(projection_master),
                "detail": "one admitted projection has one topology and one full WT/MUT transcript trace",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S1",
                "check_id": "projection_failures_explicit",
                "status": "pass",
                "observed_value": len(audit),
                "detail": "each non-admitted event-transcript projection remains in the audit",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S1",
                "check_id": "source_record_provenance_inherited",
                "status": "pass",
                "observed_value": (
                    sum(master["source_record_count"].astype(int)) if not master.empty else 0
                ),
                "detail": "source_record_count is inherited from sealed S0 observed_sample_count and is never synthesized",
            },
            {
                "source_id": SOURCE_ID,
                "stage_id": "S1",
                "check_id": "segment_lineage_explicit",
                "status": "pass",
                "observed_value": len(segment_map),
                "detail": "WT and MUT genomic segments remain normalized child rows",
            },
        ]
    )
    return {
        "event_transcript_master": master,
        "transcript_selection_audit": audit,
        "projection_master": projection_master,
        "segment_provenance": segment_map,
        "qc": qc,
    }
