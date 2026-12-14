# Biological logic | Retained introns | S0 Event frequency
# Build the event universe before testing patient counts.
# Pool the mutually exclusive paired-enriched and tumor-only routes over all
# registered pairs, including negatives.
# Require at least 3 positive patients, at least 30 registered patients and recurrence ≥10%.
# Group FDR is descriptive and cannot substitute for these patient-level calls.

"""Count-first retained-intron S0 with paired and tumor-only carrier routes."""

from __future__ import annotations

import csv
from collections import defaultdict
from importlib import import_module
from typing import Mapping, Sequence

contracts = import_module("01_contracts")
biology = import_module("03_biology")


def _ratio(numerator: int, denominator: int) -> float | str:
    return numerator / denominator if denominator else ""


def _route_counts(rows: Sequence[Mapping[str, object]]) -> dict[str, int]:
    return {
        "n_positive_paired_enriched": sum(
            biology.truthy(row["patient_paired_enriched"]) for row in rows
        ),
        "n_positive_tumor_only_expression": sum(
            biology.truthy(row["patient_tumor_only_expression"]) for row in rows
        ),
        "n_positive_high_support": sum(
            biology.truthy(row["paired_enriched_high_support"]) for row in rows
        ),
        "n_positive_exclusive": sum(biology.truthy(row["paired_normal_exclusive"]) for row in rows),
        "n_evaluable_paired": sum(biology.truthy(row["evaluable_paired"]) for row in rows),
        "n_evaluable_tumor_only_expression": sum(
            biology.truthy(row["evaluable_tumor_only_expression"]) for row in rows
        ),
        "n_evaluable_union": sum(biology.truthy(row["evaluable_pair"]) for row in rows),
        "n_min_depth_evaluable": sum(
            biology.truthy(row["minimum_depth_evaluable"]) for row in rows
        ),
    }


def _frequency_fields(counts: Mapping[str, int], n_total: int) -> dict[str, object]:
    n_positive_paired = int(counts["n_positive_paired_enriched"])
    n_positive_tumor_only = int(counts["n_positive_tumor_only_expression"])
    n_positive_union = n_positive_paired + n_positive_tumor_only
    n_evaluable_paired = int(counts["n_evaluable_paired"])
    n_evaluable_tumor_only = int(counts["n_evaluable_tumor_only_expression"])
    n_evaluable_union = int(counts["n_evaluable_union"])
    n_min_depth = int(counts["n_min_depth_evaluable"])
    if n_evaluable_union != n_evaluable_paired + n_evaluable_tumor_only:
        raise ValueError("RI union denominator does not equal the two route denominators")
    if not 0 <= n_positive_union <= n_total:
        raise ValueError("RI union-positive count is outside the dynamic cohort total")
    if not 0 <= n_evaluable_union <= n_total:
        raise ValueError("RI evidence-evaluable count is outside the dynamic cohort total")
    return {
        "n_positive": n_positive_union,
        "n_evaluable": n_evaluable_union,
        "n_total": n_total,
        "n_negative": n_total - n_positive_union,
        "n_not_evaluable": n_total - n_evaluable_union,
        "n_positive_union": n_positive_union,
        **dict(counts),
        "frequency": _ratio(n_positive_union, n_total),
        "frequency_paired_enriched": _ratio(n_positive_paired, n_total),
        "frequency_tumor_only_expression": _ratio(n_positive_tumor_only, n_total),
        "frequency_union": _ratio(n_positive_union, n_total),
        "frequency_among_min_depth_evaluable": _ratio(n_positive_paired, n_min_depth),
    }


def _sample_pairs(
    studies: Sequence[str],
    formal_sample_pairs: Mapping[str, Mapping[str, Mapping[str, str]]],
) -> tuple[
    dict[str, list[dict[str, object]]],
    list[dict[str, object]],
]:
    by_study: dict[str, list[dict[str, object]]] = {}
    sample_pair_rows: list[dict[str, object]] = []
    for study in studies:
        root = biology.study_input_root(study)
        tumor_samples = biology.read_bam_sample_order(root / "b1.txt")
        normal_samples = biology.read_bam_sample_order(root / "b2.txt")
        tumor_order = [str(row["patient_id"]) for row in tumor_samples]
        normal_order = [str(row["patient_id"]) for row in normal_samples]
        if tumor_order != normal_order or len(tumor_samples) != len(normal_samples):
            raise ValueError(f"{study}: Tumor/Normal patient order differs")
        if set(tumor_order) != set(formal_sample_pairs[study]):
            raise ValueError(f"{study}: rMATS patients differ from formal manifest")
        pairs: list[dict[str, object]] = []
        for tumor, normal in zip(tumor_samples, normal_samples):
            patient_id = str(tumor["patient_id"])
            formal = formal_sample_pairs[study][patient_id]
            if (
                str(tumor["sample_id"]) != formal["formal_tumor_sample_id"]
                or str(normal["sample_id"]) != formal["formal_normal_sample_id"]
            ):
                raise ValueError(
                    f"{study}/{patient_id}: b1/b2 sample IDs differ from formal manifest"
                )
            tumor_rsem = biology.rsem_gene_path(study, str(tumor["sample_id"]))
            normal_rsem = biology.rsem_gene_path(study, str(normal["sample_id"]))
            pair = {
                "patient_id": patient_id,
                "formal_patient_id": formal["formal_patient_id"],
                "tumor_sample_id": tumor["sample_id"],
                "normal_sample_id": normal["sample_id"],
                "tumor_bam_basename": tumor["bam_basename"],
                "normal_bam_basename": normal["bam_basename"],
                "b1_entry_index_0based": tumor["entry_index_0based"],
                "b2_entry_index_0based": normal["entry_index_0based"],
                "sample_id_source": (
                    "b1_b2_basename_alignment_suffix_removed;absolute_path_not_validated"
                ),
                "tumor_rsem_gene_path": str(tumor_rsem),
                "normal_rsem_gene_path": str(normal_rsem),
                "rsem_sample_mapping_status": "exact_sample_id_match",
            }
            pairs.append(pair)
            sample_pair_rows.append(
                {
                    "source_id": contracts.SOURCE_ID,
                    "source_subtype": contracts.SOURCE_SUBTYPE,
                    "study": study,
                    **pair,
                }
            )
        by_study[study] = pairs
    return by_study, sample_pair_rows


def _event_universe(
    studies: Sequence[str],
) -> tuple[
    dict[tuple[str, ...], dict[str, object]],
    dict[str, tuple[set[tuple[str, ...]], set[tuple[str, ...]]]],
]:
    identity: dict[tuple[str, ...], dict[str, object]] = {}
    annotation_sets: dict[str, tuple[set[tuple[str, ...]], set[tuple[str, ...]]]] = {}
    for study in studies:
        root = biology.study_input_root(study)
        novel_junctions = biology.load_annotation_keys(root / "fromGTF.novelJunction.RI.txt")
        novel_splice_sites = biology.load_annotation_keys(root / "fromGTF.novelSpliceSite.RI.txt")
        annotation_sets[study] = (novel_junctions, novel_splice_sites)
        observed: set[tuple[str, ...]] = set()
        with (root / "RI.MATS.JC.txt").open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = biology.ri_event_key(row)
                if key in observed:
                    raise ValueError(f"{study}: duplicate RI event key {key}")
                observed.add(key)
                gene_symbol = str(row["geneSymbol"]).strip('"')
                record = identity.setdefault(
                    key,
                    {
                        "event_id": biology.event_id_from_row(row),
                        "gene_id": key[0],
                        "gene_symbol": gene_symbol,
                        "chromosome": key[1],
                        "strand": key[2],
                        "intron_start_1based": int(key[3]) + 1,
                        "intron_end_1based": int(key[4]),
                        "annotation_classes": set(),
                        "studies": set(),
                    },
                )
                if record["gene_symbol"] != gene_symbol:
                    raise ValueError(f"Conflicting gene symbol for RI event {key}")
                record["annotation_classes"].add(
                    biology.annotation_class(row, novel_junctions, novel_splice_sites)
                )
                record["studies"].add(study)
    return identity, annotation_sets


def build_s0_tables(studies: tuple[str, ...], pan_cohort_id: str):
    """Build count-first S0 tables without a group-statistics admission gate."""
    normalized = tuple(biology.normalize_study(study) for study in studies)
    unknown = set(normalized) - set(biology.SUPPORTED_STUDIES)
    if not normalized or unknown:
        raise ValueError(f"Unsupported RI studies: {sorted(unknown)}")

    formal_sample_pairs = biology.load_formal_sample_pairs(biology.FORMAL_PAIR_MANIFEST)
    sample_pairs_by_study, sample_pair_rows = _sample_pairs(normalized, formal_sample_pairs)
    identity, annotation_sets = _event_universe(normalized)
    countable = {
        key: record
        for key, record in identity.items()
        if record["annotation_classes"] == {"annotated_intron"}
    }
    if not countable:
        raise ValueError("No collision-free annotated retained-intron event found")
    gene_tpm_by_sample = biology.load_paired_gene_tpm(
        sample_pairs_by_study,
        {str(record["gene_id"]) for record in countable.values()},
    )

    source_rows: list[dict[str, object]] = []
    patient_rows: list[dict[str, object]] = []
    for study in normalized:
        root = biology.study_input_root(study)
        novel_junctions, novel_splice_sites = annotation_sets[study]
        observed: set[tuple[str, ...]] = set()
        with (root / "RI.MATS.JC.txt").open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = biology.ri_event_key(row)
                if key not in countable:
                    continue
                if key in observed:
                    raise ValueError(f"{study}: duplicate countable RI event {key}")
                observed.add(key)
                current_class = biology.annotation_class(row, novel_junctions, novel_splice_sites)
                if current_class != "annotated_intron":
                    raise ValueError(f"Mixed annotation class entered RI counting: {key}")
                event_id = str(countable[key]["event_id"])
                group_pass, group_reason = biology.group_discovery_pass(row)
                source_record_id = biology.stable_id("RISRC", study, row["ID"], *key)
                source_rows.append(
                    {
                        "source_id": contracts.SOURCE_ID,
                        "source_subtype": contracts.SOURCE_SUBTYPE,
                        "source_record_id": source_record_id,
                        "study": study,
                        "rmats_event_id": row["ID"],
                        "event_id": event_id,
                        "gene_id": key[0],
                        "gene_symbol": str(row["geneSymbol"]).strip('"'),
                        "chromosome": key[1],
                        "strand": key[2],
                        "intron_start_1based": int(key[3]) + 1,
                        "intron_end_1based": int(key[4]),
                        "annotation_class": current_class,
                        "paired_pvalue": biology.optional_float(row.get("PValue", "")),
                        "paired_fdr": biology.optional_float(row["FDR"]),
                        "group_delta_psi": biology.optional_float(row["IncLevelDifference"]),
                        "group_discovery_pass": group_pass,
                        "group_discovery_reason": group_reason,
                        "rmats_version": "registered_per_study_metadata_required",
                        "prediction_boundary": (
                            "patient_count_first_RNA_splicing_evidence_not_translation"
                        ),
                    }
                )
                patient_rows.extend(
                    biology.patient_evidence_rows(
                        study,
                        event_id,
                        source_record_id,
                        sample_pairs_by_study[study],
                        row,
                        gene_tpm_by_sample,
                    )
                )

    biology.validate_unique(source_rows, ("study", "event_id"), "RI source record")
    biology.validate_unique(
        patient_rows,
        ("study", "event_id", "patient_id"),
        "RI patient evidence",
    )
    biology.validate_unique(sample_pair_rows, ("study", "patient_id"), "RI sample pair")

    study_groups: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    pan_groups: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in patient_rows:
        study_groups[(str(row["study"]), str(row["event_id"]))].append(row)
        pan_groups[str(row["event_id"])].append(row)

    source_by_key = {(str(row["study"]), str(row["event_id"])): row for row in source_rows}
    frequency_rows: list[dict[str, object]] = []
    study_rows: list[dict[str, object]] = []
    for key, rows in sorted(study_groups.items()):
        study, event_id = key
        counts = _route_counts(rows)
        n_registered = len(formal_sample_pairs[study])
        fields = _frequency_fields(counts, n_registered)
        frequency_rows.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "event_id": event_id,
                "cohort_id": study,
                **fields,
                "frequency_level": "patient_level_study",
                "deduplication_unit": "study_patient_id",
                "frequency_formula": "n_positive_union/n_total",
            }
        )
        source = source_by_key[key]
        n_evaluable = int(fields["n_evaluable_union"])
        study_rows.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "study": study,
                "event_id": event_id,
                "annotation_class": source["annotation_class"],
                "paired_fdr": source["paired_fdr"],
                "group_delta_psi": source["group_delta_psi"],
                "group_discovery_pass": source["group_discovery_pass"],
                "group_discovery_reason": source["group_discovery_reason"],
                **fields,
                "n_registered_pairs": n_registered,
                "evaluable_fraction": _ratio(n_evaluable, n_registered),
                "study_tsas_event": int(fields["n_positive"]) > 0,
            }
        )

    identity_by_event = {str(record["event_id"]): record for record in countable.values()}
    membership_rows: list[dict[str, object]] = []
    total_registered = sum(len(formal_sample_pairs[study]) for study in normalized)
    study_by_event: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in study_rows:
        study_by_event[str(row["event_id"])].append(row)
    for event_id, rows in sorted(pan_groups.items()):
        counts = _route_counts(rows)
        fields = _frequency_fields(counts, total_registered)
        frequency_rows.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "event_id": event_id,
                "cohort_id": pan_cohort_id,
                **fields,
                "frequency_level": "patient_level_pan_study_pooled",
                "deduplication_unit": "study_patient_id",
                "frequency_formula": "sum(n_positive_union)/dynamic_n_total",
            }
        )
        n_positive = int(fields["n_positive"])
        n_evaluable = int(fields["n_evaluable"])
        frequency = fields["frequency"]
        retained = bool(
            n_positive >= contracts.PAN_N_POSITIVE_MIN
            and total_registered >= contracts.PAN_N_TOTAL_MIN
            and frequency != ""
            and float(frequency) >= contracts.PAN_FREQUENCY_MIN
        )
        if n_positive < contracts.PAN_N_POSITIVE_MIN:
            reason = "pan_n_positive_below_3"
        elif total_registered < contracts.PAN_N_TOTAL_MIN:
            reason = "pan_n_total_below_30"
        elif frequency == "":
            reason = "pan_frequency_not_evaluable"
        elif float(frequency) < contracts.PAN_FREQUENCY_MIN:
            reason = "pan_frequency_below_0_10"
        else:
            reason = "annotated_tumor_gene_tpm_gt10_union_frequency_ge_0_10"
        event = identity_by_event[event_id]
        study_evidence = study_by_event[event_id]
        membership_rows.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "event_id": event_id,
                "gene_id": event["gene_id"],
                "gene_symbol": event["gene_symbol"],
                "chromosome": event["chromosome"],
                "strand": event["strand"],
                "intron_start_1based": event["intron_start_1based"],
                "intron_end_1based": event["intron_end_1based"],
                "annotation_class": "annotated_intron",
                **fields,
                "n_registered_pairs": total_registered,
                "evaluable_fraction": _ratio(n_evaluable, total_registered),
                "n_studies_observed": len(study_evidence),
                "n_studies_evaluable": sum(
                    int(row["n_evaluable_union"]) > 0 for row in study_evidence
                ),
                "n_studies_group_pass": sum(
                    biology.truthy(row["group_discovery_pass"]) for row in study_evidence
                ),
                "n_studies_positive": sum(int(row["n_positive"]) > 0 for row in study_evidence),
                "any_paired_group_discovery_pass": any(
                    biology.truthy(row["group_discovery_pass"]) for row in study_evidence
                ),
                "retained_for_ri_s1": retained,
                "membership_reason": reason,
            }
        )

    positive_sample_rows = [
        {column: row[column] for column in contracts.S0_POSITIVE_SAMPLE_MAPPING_COLUMNS}
        for row in patient_rows
        if biology.truthy(row["qualified_ri_carrier"])
    ]
    normal_na_rows = [
        {column: row[column] for column in contracts.S0_NORMAL_NA_EXPRESSION_COLUMNS}
        for row in patient_rows
        if str(row["normal_psi_status"]) == "not_evaluable"
    ]
    biology.validate_unique(
        positive_sample_rows,
        ("study", "event_id", "patient_id"),
        "RI positive sample mapping",
    )
    biology.validate_unique(study_rows, ("study", "event_id"), "RI study TSAS")
    biology.validate_unique(membership_rows, ("source_id", "event_id"), "RI membership")
    qc_rows = [
        biology.qc_row(
            "S0",
            "count_first_annotated_event_universe_nonempty",
            bool(countable),
            len(countable),
            "all collision-free events annotated in every observed study enter counting",
        ),
        biology.qc_row(
            "S0",
            "group_statistics_not_used_for_membership",
            True,
            sum(biology.truthy(row["group_discovery_pass"]) for row in source_rows),
            "paired FDR and group delta PSI are audit-only fields",
        ),
        biology.qc_row(
            "S0",
            "rsem_sample_mapping_complete",
            all(
                row["rsem_sample_mapping_status"] == "exact_sample_id_match"
                for row in sample_pair_rows
            ),
            len(sample_pair_rows) * 2,
            "every registered Tumor and Normal sample has an exact RSEM path",
        ),
        biology.qc_row(
            "S0",
            "tumor_gene_tpm_status_consistency",
            all(
                biology.truthy(row["tumor_gene_expression_pass"])
                == (float(row["tumor_gene_tpm"]) > contracts.TUMOR_GENE_TPM_MIN_EXCLUSIVE)
                and row["tumor_gene_expression_status"]
                == (
                    "tumor_gene_tpm_gt_10"
                    if biology.truthy(row["tumor_gene_expression_pass"])
                    else "tumor_gene_tpm_le_10"
                )
                for row in patient_rows
            ),
            len(patient_rows),
            "Tumor expression status uses a strict TPM > 10 threshold for every patient-event",
        ),
        biology.qc_row(
            "S0",
            "tumor_gene_tpm_strict_gate",
            all(
                not biology.truthy(row["qualified_ri_carrier"])
                or (
                    float(row["tumor_gene_tpm"]) > contracts.TUMOR_GENE_TPM_MIN_EXCLUSIVE
                    and biology.truthy(row["tumor_gene_expression_pass"])
                    and row["tumor_gene_expression_status"] == "tumor_gene_tpm_gt_10"
                )
                for row in patient_rows
            ),
            sum(biology.truthy(row["qualified_ri_carrier"]) for row in patient_rows),
            "every A/B-route RI-positive patient has exact Tumor RSEM gene TPM > 10",
        ),
        biology.qc_row(
            "S0",
            "carrier_routes_mutually_exclusive",
            all(
                not (
                    biology.truthy(row["patient_paired_enriched"])
                    and biology.truthy(row["patient_tumor_only_expression"])
                )
                for row in patient_rows
            ),
            len(patient_rows),
            "Normal PSI availability makes paired and tumor-only routes disjoint",
        ),
        biology.qc_row(
            "S0",
            "union_frequency_recomputed_from_counts",
            all(
                not str(row["frequency"]).strip()
                or abs(float(row["frequency"]) - int(row["n_positive"]) / int(row["n_total"]))
                < 1e-12
                for row in membership_rows
                if int(row["n_total"]) > 0
            ),
            len(membership_rows),
            "public-cohort frequency is union-positive divided by dynamic total",
        ),
        biology.qc_row(
            "S0",
            "positive_negative_partition_dynamic_total",
            all(
                int(row["n_positive"]) + int(row["n_negative"]) == int(row["n_total"])
                for row in membership_rows
            ),
            len(membership_rows),
            "n_negative is operational non-positive and includes not-evaluable pairs",
        ),
        biology.qc_row(
            "S0",
            "positive_sample_mapping_closure",
            len(positive_sample_rows)
            == sum(biology.truthy(row["qualified_ri_carrier"]) for row in patient_rows),
            len(positive_sample_rows),
            "every union-positive patient-event retains one exact sample mapping",
        ),
    ]
    return {
        "source_records": source_rows,
        "patient_evidence": patient_rows,
        "study_tsas": study_rows,
        "event_frequency": frequency_rows,
        "event_membership": membership_rows,
        "qc": qc_rows,
        "positive_sample_mapping": positive_sample_rows,
        "sample_pairs": sample_pair_rows,
        "normal_na_expression_evidence": normal_na_rows,
    }
