# Biological logic | SNVs and indels | S2 Sequence reconstruction
# Convert successful reconstructions and failures into context and exclusion tables.
# Compare local WT and altered sequences across the maximum peptide span to identify
# equivalent effects.
# The S2 entry installs the dual-resource grouping rule before this analysis runs.

"""Formalize reconstructed SNV/INDEL S2 sequence contexts and QC."""

from __future__ import annotations

import os
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from importlib import import_module
from pathlib import Path

# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S2"
PROJECTION_MODEL = "hgvsc_to_same_build_gencode_transcript_cds"
MAX_GENERATED_PEPTIDE_LENGTH = 25
# =============================================================================


SCRIPT_ROOT = Path(__file__).resolve().parent


def _local_module(module_name: str, filename: str):
    """Import one numbered S2 component and reject path shadowing."""
    module = import_module(module_name)
    expected = (SCRIPT_ROOT / filename).resolve()
    if Path(module.__file__).resolve() != expected:
        raise ImportError(f"Loaded unexpected SNV/INDEL S2 module: {filename}")
    return module


INPUT_DATA = _local_module("01_input_data", "01_input_data.py")
TRANSCRIPT_MODELS = _local_module("02_transcript_models", "02_transcript_models.py")
RECONSTRUCTION = _local_module("03_variant_reconstruction", "03_variant_reconstruction.py")
STAGE_OUTPUT = _local_module("05_stage_output", "05_stage_output.py")
ReferenceBundle = INPUT_DATA.ReferenceBundle
translation_table_for_contig = INPUT_DATA.translation_table_for_contig
audit_protein_effect = RECONSTRUCTION.protein_effect_audit
readable_hgvsc = RECONSTRUCTION.readable_hgvsc
reference_guided_proteins = RECONSTRUCTION.reference_guided_proteins


def protein_event_effect_signature(row: dict[str, object]) -> tuple[object, ...]:
    """Return the sequence window that can change any generated peptide.

    Full transcript proteins may differ outside the altered region because the
    source databases selected different isoforms or GENCODE releases. Those
    distant residues cannot change an HLA-I/HLA-II peptide spanning the event and must
    not turn an otherwise equivalent cross-build protein event into a false
    conflict. Each full WT protein still has to pass its own exact reference
    validation before this adjudication.
    """
    start_aa = int(row["changed_region_start_aa_1based"])
    end_aa = int(row["changed_region_end_aa_1based"])
    deletion_junction = (
        row.get("effect_route") == "inframe_indel"
        and end_aa == start_aa - 1
        and len(str(row["wt_protein_sequence"])) > len(str(row["mut_protein_sequence"]))
    )
    if start_aa < 1 or (end_aa < start_aa and not deletion_junction):
        raise ValueError(
            f"Invalid changed-region bounds for {row.get('context_id', '')}: {start_aa}-{end_aa}"
        )
    left = max(0, start_aa - 1 - (MAX_GENERATED_PEPTIDE_LENGTH - 1))
    right = end_aa + (MAX_GENERATED_PEPTIDE_LENGTH - 1)
    wt_protein = str(row["wt_protein_sequence"])
    mut_protein = str(row["mut_protein_sequence"])
    return (
        start_aa,
        end_aa,
        wt_protein[left:right],
        mut_protein[left:right],
    )


def adjudicate_primary_contexts(contexts: list[dict[str, object]]) -> None:
    """Mark one peptide-equivalent primary context per source protein event."""
    groups: dict[tuple[str, str, str], list[dict[str, object]]] = defaultdict(list)
    for row in contexts:
        groups[
            (
                str(row["source_id"]),
                str(row["gene_id"]).split(".", 1)[0],
                str(row["protein_change"]),
            )
        ].append(row)
    for rows in groups.values():
        signatures = {protein_event_effect_signature(row) for row in rows}
        if len(signatures) != 1:
            for row in rows:
                row["context_selection_status"] = "conflicting_protein_event_context"
            continue
        primary = sorted(
            rows,
            key=lambda row: (
                0 if row["genome_build"] == "GRCh38" else 1,
                str(row["transcript_id"]),
                str(row["variant_id"]),
                str(row["context_id"]),
            ),
        )[0]
        for row in rows:
            row["context_selection_status"] = (
                "primary_protein_event_context"
                if row is primary
                else "secondary_equivalent_protein_event_context"
            )


def legacy_input_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Shape formal S1 relations for the accepted reconstruction functions."""
    shaped = []
    for row in rows:
        shaped.append(
            {
                **row,
                "source": row["source_id"],
                "hotspot_id": f"{row['gene_symbol']}|{row['protein_change']}",
                "dna_variant_type": row["source_id"],
                "variant_classification": row.get("variant_consequence", ""),
            }
        )
    return sorted(
        shaped,
        key=lambda row: (
            row["source_id"],
            row["event_id"],
            row["variant_id"],
            row["transcript_id"],
        ),
    )


def hgvsc_transcript_match_status(row: dict[str, str]) -> str:
    """Require any ENST-qualified HGVSc to name the selected transcript."""
    hgvsc = str(row.get("hgvsc", "")).strip()
    if not hgvsc:
        raise ValueError("missing_hgvsc")
    if ":" not in hgvsc:
        if not hgvsc.startswith("c."):
            raise ValueError("unsupported_non_coding_hgvsc")
        return "unqualified_hgvsc_applied_to_selected_transcript"
    prefix, coding_change = hgvsc.rsplit(":", 1)
    if not coding_change.startswith("c."):
        raise ValueError("unsupported_non_coding_hgvsc")
    if prefix.startswith("ENST"):
        selected_base = row["transcript_id"].split(".", 1)[0]
        hgvsc_base = prefix.split(".", 1)[0]
        if selected_base != hgvsc_base:
            raise ValueError("hgvsc_transcript_does_not_match_selected_transcript")
        return "qualified_hgvsc_matches_selected_transcript"
    raise ValueError("unsupported_hgvsc_reference_prefix")


def translate_coding_sequence(sequence: str, translation_table: int) -> tuple[str, bool]:
    """Translate one CDS with the nuclear or vertebrate mitochondrial code."""
    return RECONSTRUCTION.translate_with_stop(sequence, translation_table)


def review_hgvsc_fields(row: dict[str, str]) -> dict[str, str]:
    """Separate provider HGVSc provenance from the review-facing gene label."""
    source_hgvsc = str(row.get("hgvsc", "")).strip()
    try:
        review_hgvsc = readable_hgvsc(row.get("gene_symbol", ""), source_hgvsc)
    except ValueError:
        review_hgvsc = ""
    return {
        "source_hgvsc": source_hgvsc,
        "hgvsc": review_hgvsc,
    }


def hgvsc_transcript_exclusion(row: dict[str, str], reason: str) -> dict[str, object]:
    """Represent one rejected HGVSc/transcript relation at the formal S2 grain."""
    return {
        **{
            field: row.get(field, "")
            for field in (
                "source_id",
                "source_gene_symbol",
                "source_event_id",
                "gene_id",
                "gene_symbol",
                "gene_identity_source",
                "gene_identity_status",
            )
        },
        "event_id": row["event_id"],
        "protein_change": row["protein_change"],
        "variant_id": row["variant_id"],
        "genome_build": row["genome_build"],
        "transcript_id": row["transcript_id"],
        "projection_model": PROJECTION_MODEL,
        "failed_step": "hgvsc_transcript_validation",
        "qc_reason": reason,
        **review_hgvsc_fields(row),
        "hgvsp": row["hgvsp"],
        "transcript_resolution_status": "not_attempted",
        "reference_protein_id": "",
        "wt_reference_translation_status": "",
        "reference_translation_compatible": "",
        "reference_translation_rule": "",
    }


def unique_index(
    rows: list[dict[str, object]], key_field: str, label: str
) -> dict[str, dict[str, object]]:
    """Build an internal index while forbidding row-order overwrite."""
    index: dict[str, dict[str, object]] = {}
    for row in rows:
        key = str(row[key_field])
        if key in index:
            raise ValueError(f"Duplicate {label}; silent overwrite is forbidden: {key}")
        index[key] = row
    return index


def unique_lineage_index(
    rows: list[dict[str, str]],
) -> dict[tuple[str, str, str, str], dict[str, str]]:
    """Index the formal source-event-variant-transcript parent grain."""
    index: dict[tuple[str, str, str, str], dict[str, str]] = {}
    for row in rows:
        key = (
            row["source_id"],
            row["event_id"],
            row["variant_id"],
            row["transcript_id"],
        )
        if key in index:
            raise ValueError(f"Duplicate S1 lineage; silent overwrite is forbidden: {key}")
        index[key] = row
    return index


def apply_reference_guided_reconstruction(
    audits: list[dict[str, object]],
    legacy_contexts: list[dict[str, object]],
    successful: list[dict[str, object]],
    reference_proteins: dict[str, dict[str, str]],
    translation_table: int,
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    """Use the ENST protein as WT and translate the mutant CDS from its HGVSp codon."""
    audit_by_id = unique_index(audits, "reconstruction_id", "S2 reconstruction audit ID")
    context_by_id = unique_index(
        legacy_contexts, "reconstruction_id", "S2 legacy context reconstruction ID"
    )
    accepted: list[dict[str, object]] = []
    for row in successful:
        reconstruction_id = str(row["reconstruction_id"])
        transcript_base = str(row["transcript_id_gencode_v49"]).split(".", 1)[0]
        reference = reference_proteins.get(transcript_base)
        if reference is None:
            raise ValueError(
                f"Missing resolved ENST protein during reference-guided reconstruction: "
                f"{transcript_base}"
            )
        wt_protein, mut_protein, mut_stop_found = reference_guided_proteins(
            reference["protein_sequence"],
            str(row["mut_coding_sequence"]),
            str(row["protein_change"]),
            translation_table,
        )
        effect = audit_protein_effect(str(row["protein_change"]), wt_protein, mut_protein)
        valid = (
            bool(effect["expected_wt_aa_matches"])
            and bool(effect["expected_mut_aa_matches"])
            and bool(effect["protein_change_position_consistent"])
        )
        reason = ""
        if not valid:
            reason = "reference_guided_HGVSp_translation_mismatch"
        elif effect["effect_route"] == "frameshift" and not mut_stop_found:
            reason = "reference_guided_frameshift_stop_not_found"
        elif effect["effect_route"] == "frameshift" and not bool(
            effect["frameshift_stop_distance_matches_hgvsp"]
        ):
            reason = "reference_guided_frameshift_stop_distance_mismatch"

        audit = audit_by_id[reconstruction_id]
        audit.update(effect)
        audit.update(
            {
                "wt_protein_length": len(wt_protein),
                "mut_protein_length": len(mut_protein),
                "wt_protein_sequence": wt_protein,
                "mut_protein_sequence": mut_protein,
                "mut_stop_codon_found": mut_stop_found,
                "protein_reconstruction_model": "ENST_reference_protein_prefix_plus_HGVSc_mutant_CDS_tail",
            }
        )
        if reason:
            audit.update(
                {
                    "sequence_reconstruction_status": "review_required",
                    "sequence_reconstruction_reason": reason,
                }
            )
            continue

        row.update(effect)
        row.update(
            {
                "wt_protein": wt_protein,
                "mut_protein": mut_protein,
                "wt_protein_sequence": wt_protein,
                "mut_protein_sequence": mut_protein,
                "protein_reconstruction_model": "ENST_reference_protein_prefix_plus_HGVSc_mutant_CDS_tail",
            }
        )
        context = context_by_id.get(reconstruction_id)
        if context is not None:
            prefix = int(effect["common_prefix_aa"])
            wt_end = int(effect["wt_changed_end_aa"])
            mut_end = int(effect["mut_changed_end_aa"])
            context.update(
                {
                    "wt_reference_protein_context_aa": wt_protein[
                        max(0, prefix - 30) : min(len(wt_protein), wt_end + 30)
                    ],
                    "mut_protein_context_aa": mut_protein[
                        max(0, prefix - 30) : min(len(mut_protein), mut_end + 30)
                    ],
                }
            )
        accepted.append(row)
    return audits, legacy_contexts, accepted


def formalize_tables(
    s1_rows: list[dict[str, str]],
    audits: list[dict[str, object]],
    legacy_contexts: list[dict[str, object]],
    successful: list[dict[str, object]],
    bundles: dict[str, ReferenceBundle],
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    """Convert legacy row-order internals to deterministic formal biological keys."""
    s1_by_lineage = unique_lineage_index(s1_rows)
    success_by_reconstruction = unique_index(
        successful, "reconstruction_id", "S2 successful reconstruction ID"
    )
    context_by_reconstruction = unique_index(
        legacy_contexts, "reconstruction_id", "S2 legacy context reconstruction ID"
    )
    contexts: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    for audit in audits:
        lineage = (
            str(audit.get("source_id", audit.get("source", ""))),
            str(audit.get("event_id", "")),
            str(audit.get("variant_id", "")),
            str(audit.get("transcript_id", audit.get("transcript_id_input", ""))),
        )
        parent = s1_by_lineage.get(lineage)
        if parent is None:
            raise ValueError(f"S2 reconstruction row lost S1 lineage: {lineage}")
        reconstruction_id = str(audit["reconstruction_id"])
        bundle = bundles[parent["genome_build"]]
        success = success_by_reconstruction.get(reconstruction_id)
        legacy_context = context_by_reconstruction.get(reconstruction_id, {})
        if success is None:
            hgvsc_fields = review_hgvsc_fields(parent)
            exclusions.append(
                {
                    **{
                        field: parent.get(field, "")
                        for field in (
                            "source_id",
                            "source_gene_symbol",
                            "source_event_id",
                            "gene_id",
                            "gene_symbol",
                            "gene_identity_source",
                            "gene_identity_status",
                        )
                    },
                    "event_id": parent["event_id"],
                    "protein_change": parent["protein_change"],
                    "variant_id": parent["variant_id"],
                    "genome_build": parent["genome_build"],
                    "transcript_id": parent["transcript_id"],
                    "projection_model": PROJECTION_MODEL,
                    "failed_step": "sequence_reconstruction",
                    "qc_reason": audit.get(
                        "sequence_reconstruction_reason",
                        "unknown_reconstruction_failure",
                    ),
                    **hgvsc_fields,
                    "hgvsp": parent["hgvsp"],
                    "transcript_resolution_status": audit.get("transcript_resolution_status", ""),
                    "reference_protein_id": audit.get("protein_id_gencode_v49", ""),
                    "wt_reference_translation_status": audit.get(
                        "wt_reference_translation_status", ""
                    ),
                    "reference_translation_compatible": audit.get(
                        "reference_translation_compatible", "false"
                    ),
                    "reference_translation_rule": audit.get("reference_translation_rule", ""),
                }
            )
            continue
        mut_protein = str(success["mut_protein"])
        context_id = (
            f"{parent['event_id']} | {parent['variant_id']} | "
            f"{parent['transcript_id']} | mutant ORF"
        )
        hgvsc_fields = review_hgvsc_fields(parent)
        contexts.append(
            {
                **{
                    field: parent.get(field, "")
                    for field in (
                        "source_id",
                        "source_gene_symbol",
                        "source_event_id",
                        "gene_id",
                        "gene_symbol",
                        "gene_identity_source",
                        "gene_identity_status",
                    )
                },
                "event_id": parent["event_id"],
                "protein_change": parent["protein_change"],
                "variant_id": parent["variant_id"],
                "genome_build": parent["genome_build"],
                "transcript_symbol": parent["transcript_symbol"],
                "transcript_id": str(success["transcript_id_gencode_v49"]),
                "context_id": context_id,
                "context_type": "mutant_protein_context",
                "projection_model": PROJECTION_MODEL,
                "reading_frame": 0,
                "orf_start_aa_1based": 1,
                "orf_end_aa_1based": len(mut_protein),
                "effect_route": success["effect_route"],
                **hgvsc_fields,
                "hgvsp": parent["hgvsp"],
                "transcript_strand": success.get("transcript_strand", ""),
                "reference_bundle_id": bundle.bundle_id,
                "reference_annotation_version": bundle.annotation_version,
                "reference_genome_build": bundle.genome_build,
                "reference_gtf": str(bundle.gtf),
                "reference_genome_fasta": str(bundle.genome_fasta),
                "coordinate_system": "GTF_1based_closed_to_pysam_0based_half_open",
                "wt_coding_sequence": success["wt_coding_sequence"],
                "mut_coding_sequence": success["mut_coding_sequence"],
                "wt_cds_translation": success.get("raw_assembled_wt_translation", ""),
                "wt_protein_sequence": success["wt_protein"],
                "mut_protein_sequence": mut_protein,
                "changed_region_start_aa_1based": int(success["common_prefix_aa"]) + 1,
                "changed_region_end_aa_1based": int(success["mut_changed_end_aa"]),
                "wt_reference_context_nt": legacy_context.get("wt_reference_context_nt", ""),
                "mut_sequence_context_nt": legacy_context.get("mut_minigene_context_nt", ""),
                "wt_reference_protein_context_aa": legacy_context.get(
                    "wt_reference_protein_context_aa", ""
                ),
                "mut_protein_context_aa": legacy_context.get("mut_protein_context_aa", ""),
                "hgvsc_transcript_match_status": parent["hgvsc_transcript_match_status"],
                "hgvsc_ref_match_status": "pass",
                "translation_table": translation_table_for_contig(parent["chromosome"]),
                "reference_protein_id": success.get("protein_id_gencode_v49", ""),
                "reference_protein_fasta": success.get("reference_protein_fasta_path", ""),
                "wt_reference_translation_status": success.get(
                    "wt_reference_translation_status", ""
                ),
                "reference_translation_exact_match": success.get(
                    "reference_translation_exact_match", ""
                ),
                "reference_translation_compatible": success.get(
                    "reference_translation_compatible", ""
                ),
                "reference_translation_rule": success.get("reference_translation_rule", ""),
                "sequence_reconstruction_status": success["sequence_reconstruction_status"],
            }
        )
    contexts.sort(
        key=lambda row: tuple(
            str(row[field])
            for field in (
                "source_id",
                "event_id",
                "variant_id",
                "transcript_id",
                "context_type",
            )
        )
    )
    adjudicate_primary_contexts(contexts)
    exclusions.sort(
        key=lambda row: tuple(
            str(row[field])
            for field in (
                "source_id",
                "event_id",
                "variant_id",
                "transcript_id",
                "qc_reason",
            )
        )
    )
    qc: list[dict[str, object]] = []
    for source_id in ("SNV", "INDEL"):
        source_input = sum(row["source_id"] == source_id for row in s1_rows)
        source_pass = sum(row["source_id"] == source_id for row in contexts)
        source_fail = sum(row["source_id"] == source_id for row in exclusions)
        checks = (
            (
                "s1_relations_partitioned",
                source_pass + source_fail == source_input,
                f"input={source_input};pass={source_pass};fail={source_fail}",
                "every S1 variant-event-transcript relation is retained or explicitly excluded",
            ),
            (
                "sequence_context_formal_keys_unique",
                True,
                source_pass,
                "contract validator enforces the SNV/INDEL context primary key",
            ),
            (
                "reference_build_boundary_explicit",
                all(
                    row["reference_genome_build"] == row["genome_build"]
                    for row in contexts
                    if row["source_id"] == source_id
                ),
                ";".join(
                    sorted(
                        {row["genome_build"] for row in s1_rows if row["source_id"] == source_id}
                    )
                ),
                "each HGVSc is applied to transcript sequence assembled from the matching genome build; no liftover",
            ),
            (
                "hgvsc_transcript_and_ref_validated",
                all(
                    row["hgvsc_ref_match_status"] == "pass"
                    for row in contexts
                    if row["source_id"] == source_id
                ),
                source_pass,
                "qualified transcript IDs match selected ENST and HGVSc REF is checked against assembled transcript CDS",
            ),
            (
                "wt_cds_matches_same_release_protein_fasta",
                all(
                    row["reference_translation_compatible"] == "true"
                    for row in contexts
                    if row["source_id"] == source_id
                ),
                source_pass,
                "admitted WT CDS is either an exact same-release protein match or a documented non_ATG_start first-residue-only compatibility case; neither sequence is rewritten",
            ),
            (
                "protein_event_primary_context_unique",
                all(
                    row["context_selection_status"] != "conflicting_protein_event_context"
                    for row in contexts
                    if row["source_id"] == source_id
                ),
                sum(
                    row["context_selection_status"] == "primary_protein_event_context"
                    for row in contexts
                    if row["source_id"] == source_id
                ),
                "one GRCh38-preferred primary context is selected per equivalent protein event; all secondary lineages remain auditable",
            ),
        )
        for check_id, passed, observed, detail in checks:
            qc.append(
                {
                    "source_id": source_id,
                    "stage_id": STAGE_ID,
                    "check_id": check_id,
                    "status": "pass" if passed else "fail",
                    "observed_value": observed,
                    "detail": detail,
                }
            )
    return contexts, exclusions, qc


def reference_translation_systemic_qc(
    source_id: str,
    contexts: list[dict[str, object]],
    exclusions: list[dict[str, object]],
) -> dict[str, object]:
    """Block only when an attempted source has zero reference-validated transcripts."""
    source_exclusions = [row for row in exclusions if row["source_id"] == source_id]
    n_reference_failed = sum(
        row["failed_step"] == "wt_reference_translation_validation" for row in source_exclusions
    )
    n_reference_passed = sum(row["source_id"] == source_id for row in contexts) + sum(
        row["failed_step"] == "sequence_reconstruction"
        and row.get("reference_translation_compatible") == "true"
        for row in source_exclusions
    )
    n_reference_attempted = n_reference_passed + n_reference_failed
    systemic_pass = n_reference_attempted == 0 or n_reference_passed > 0
    return {
        "source_id": source_id,
        "stage_id": STAGE_ID,
        "check_id": "wt_reference_translation_not_systemically_empty",
        "status": "pass" if systemic_pass else "fail",
        "observed_value": (
            f"attempted={n_reference_attempted};pass={n_reference_passed};fail={n_reference_failed}"
        ),
        "detail": (
            "record-level failures are allowed, but a source with no reference-validated "
            "transcript is treated as a systematic bundle or parser failure"
        ),
    }


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + f"_snv_indel_{os.getpid()}"
    project_root = INPUT_DATA.project_root()
    s1_rows, bundles, _s1_root, stage_root, inputs = INPUT_DATA.load_inputs(project_root)
    inputs.update(
        {
            "s2_input_component": SCRIPT_ROOT / "01_input_data.py",
            "s2_transcript_models_component": SCRIPT_ROOT / "02_transcript_models.py",
            "s2_variant_reconstruction_component": SCRIPT_ROOT / "03_variant_reconstruction.py",
            "s2_context_analysis_component": SCRIPT_ROOT / "04_context_analysis.py",
            "s2_stage_output_component": SCRIPT_ROOT / "05_stage_output.py",
        }
    )
    outputs = {
        "sequence_context_master": stage_root / "01_sequence_context_master.tsv",
        "sequence_exclusion_audit": stage_root / "02_sequence_exclusion_audit.tsv",
        "s2_qc": stage_root / "03_qc.tsv",
    }
    state = STAGE_OUTPUT.start_stage(stage_root, run_id)
    try:
        admitted_rows: list[dict[str, str]] = []
        prefix_exclusions: list[dict[str, object]] = []
        for row in s1_rows:
            candidate = dict(row)
            try:
                candidate["hgvsc_transcript_match_status"] = hgvsc_transcript_match_status(row)
            except ValueError as error:
                prefix_exclusions.append(hgvsc_transcript_exclusion(row, str(error)))
                continue
            admitted_rows.append(candidate)
        all_audits: list[dict[str, object]] = []
        all_legacy_contexts: list[dict[str, object]] = []
        all_successful: list[dict[str, object]] = []
        for build, bundle in bundles.items():
            build_rows = [row for row in admitted_rows if row["genome_build"] == build]
            if not build_rows:
                continue
            records = legacy_input_rows(build_rows)
            transcript_bases = {row["transcript_id"].split(".", 1)[0] for row in records}
            rescue_genes = {row["gene_symbol"] for row in records}
            models, transcript_audits = TRANSCRIPT_MODELS.build_transcript_models_from_gencode(
                bundle.root,
                transcript_bases,
                rescue_genes,
                translation_table_for_contig,
                gtf_name=bundle.gtf_name,
                genome_fasta_name=bundle.genome_fasta_name,
                protein_fasta_name=bundle.protein_fasta_name,
                annotation_version=bundle.annotation_version,
            )
            reference_proteins, _ = TRANSCRIPT_MODELS.load_target_protein_translations(
                bundle.protein_fasta, transcript_bases
            )
            reference_valid_records: list[dict[str, str]] = []
            for record in records:
                base = record["transcript_id"].split(".", 1)[0]
                transcript_audit = transcript_audits.get(base, {})
                reference_status = transcript_audit.get(
                    "wt_reference_translation_status",
                    "gencode_transcript_model_missing",
                )
                if TRANSCRIPT_MODELS.wt_reference_translation_is_acceptable(reference_status):
                    reference_valid_records.append(record)
                    continue
                hgvsc_fields = review_hgvsc_fields(record)
                prefix_exclusions.append(
                    {
                        **{
                            field: record.get(field, "")
                            for field in (
                                "source_id",
                                "source_gene_symbol",
                                "source_event_id",
                                "gene_id",
                                "gene_symbol",
                                "gene_identity_source",
                                "gene_identity_status",
                            )
                        },
                        "event_id": record["event_id"],
                        "protein_change": record["protein_change"],
                        "variant_id": record["variant_id"],
                        "genome_build": record["genome_build"],
                        "transcript_id": record["transcript_id"],
                        "projection_model": PROJECTION_MODEL,
                        "failed_step": "wt_reference_translation_validation",
                        "qc_reason": reference_status,
                        **hgvsc_fields,
                        "hgvsp": record["hgvsp"],
                        "transcript_resolution_status": "not_attempted",
                        "reference_protein_id": transcript_audit.get("protein_id_gencode_v49", ""),
                        "wt_reference_translation_status": reference_status,
                        "reference_translation_compatible": transcript_audit.get(
                            "reference_translation_compatible", "false"
                        ),
                        "reference_translation_rule": transcript_audit.get(
                            "reference_translation_rule", ""
                        ),
                    }
                )
            records = reference_valid_records
            for translation_table in sorted(
                {translation_table_for_contig(row["chromosome"]) for row in records}
            ):
                table_records = [
                    row
                    for row in records
                    if translation_table_for_contig(row["chromosome"]) == translation_table
                ]
                audits, legacy_contexts, successful = RECONSTRUCTION.reconstruct_records(
                    table_records, models, translation_table
                )
                audits, legacy_contexts, successful = apply_reference_guided_reconstruction(
                    audits,
                    legacy_contexts,
                    successful,
                    reference_proteins,
                    translation_table,
                )
                for table_rows in (audits, legacy_contexts, successful):
                    for item in table_rows:
                        item["reconstruction_id"] = (
                            f"{build}_table{translation_table}_{item['reconstruction_id']}"
                        )
                TRANSCRIPT_MODELS.enrich_sequence_audit(audits, transcript_audits)
                TRANSCRIPT_MODELS.enrich_sequence_audit(legacy_contexts, transcript_audits)
                TRANSCRIPT_MODELS.enrich_sequence_audit(successful, transcript_audits)
                all_audits.extend(audits)
                all_legacy_contexts.extend(legacy_contexts)
                all_successful.extend(successful)
        contexts, exclusions, qc = formalize_tables(
            admitted_rows, all_audits, all_legacy_contexts, all_successful, bundles
        )
        exclusions.extend(prefix_exclusions)
        exclusions.sort(
            key=lambda row: tuple(
                str(row[field])
                for field in (
                    "source_id",
                    "event_id",
                    "variant_id",
                    "transcript_id",
                    "qc_reason",
                )
            )
        )
        for row in qc:
            if row["check_id"] != "s1_relations_partitioned":
                continue
            source_id = row["source_id"]
            n_input = sum(item["source_id"] == source_id for item in s1_rows)
            n_pass = sum(item["source_id"] == source_id for item in contexts)
            n_fail = sum(item["source_id"] == source_id for item in exclusions)
            row["status"] = "pass" if n_pass + n_fail == n_input else "fail"
            row["observed_value"] = f"input={n_input};pass={n_pass};fail={n_fail}"
        for source_id in ("SNV", "INDEL"):
            qc.append(reference_translation_systemic_qc(source_id, contexts, exclusions))
        outputs = STAGE_OUTPUT.publish_tables(stage_root, contexts, exclusions, qc)
        counts = Counter(row["source_id"] for row in contexts)
        fails = Counter(row["source_id"] for row in exclusions)
        STAGE_OUTPUT.write_stage_evidence(
            project_root=project_root,
            stage_root=stage_root,
            run_id=run_id,
            started_at_epoch=started,
            input_paths=inputs,
            input_row_counts={"s1_event_transcript_master": len(s1_rows)},
            output_paths=outputs,
            output_row_counts={
                "sequence_context_master": len(contexts),
                "sequence_exclusion_audit": len(exclusions),
                "s2_qc": len(qc),
            },
            counts_by_source={
                source: {
                    "n_input": sum(row["source_id"] == source for row in s1_rows),
                    "n_pass": counts[source],
                    "n_fail": fails[source],
                }
                for source in ("SNV", "INDEL")
            },
        )
        failed_checks = [row for row in qc if row["status"] != "pass"]
        if failed_checks:
            failed_ids = ";".join(f"{row['source_id']}:{row['check_id']}" for row in failed_checks)
            raise ValueError(f"Blocking S2 QC failed: {failed_ids}")
        STAGE_OUTPUT.complete_stage(stage_root, run_id)
    except Exception as error:
        STAGE_OUTPUT.fail_stage(stage_root, state, error)
        raise
    return 0
