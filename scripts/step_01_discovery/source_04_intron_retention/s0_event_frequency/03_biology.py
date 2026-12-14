# Biological logic | Retained introns | S0 Event frequency
# Align tumor and normal rMATS vectors to the same patient.
# Both routes require tumor PSI ≥0.10, IJC ≥10, depth ≥20, each of the three
# retention components ≥3 and gene TPM >10.
# With both PSI values, require normal depth ≥10, delta PSI ≥0.10 and fold ≥1.5.
# A measured zero normal PSI passes the fold test.
# For missing normal PSI require zero normal IJC and SJC and normal gene TPM <1.

"""Retained-intron S0-S3 biology adapted to the canonical Splicing schemas."""

from __future__ import annotations

import base64
import json
import math
import os
import csv
import re
import zlib
from collections import defaultdict
from importlib import import_module
from pathlib import Path
from typing import Mapping, Sequence

from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd

contracts = import_module("01_contracts")

# =============================================================================
# Parameters
# =============================================================================
SUPPORTED_STUDIES = ("03", "04", "05", "06", "07", "08", "09", "10", "comics")
RMATS_SOURCE_ROOT = Path(
    os.environ.get(
        "RI_RMATS_SOURCE_ROOT",
        "/opt/gcneo/data/Bulk_RNAseq_Data/rmats_results/RI_results",
    )
)
RSEM_ROOT = Path(
    os.environ.get(
        "RI_RSEM_ROOT",
        "/opt/gcneo/data/RSEM_matrix",
    )
)
FORMAL_PAIR_MANIFEST = Path(
    os.environ.get(
        "RI_FORMAL_PAIR_MANIFEST",
        "data/paired_samples.tsv",
    )
)
GTF_PATH = Path(
    os.environ.get(
        "RI_GTF_PATH",
        "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.primary_assembly.annotation.gtf",
    )
)
GENOME_FASTA_PATH = Path(
    os.environ.get(
        "RI_GENOME_FASTA_PATH",
        "/opt/gcneo/data/refdata/gencode_ref_v49/GRCh38.primary_assembly.genome.fa",
    )
)
PROTEIN_FASTA_PATH = Path(
    os.environ.get(
        "RI_PROTEIN_FASTA_PATH",
        "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.pc_translations.fa",
    )
)
TRANSCRIPT_SELECTION = "exact_two_boundary_adjacent_protein_coding_gencode_v49"
PROJECTION_MODEL = "complete_retained_intron_insertion_gencode_v49"
PROJECTION_ASSUMPTION = "reference_projected_full_intron_retention"
PROJECTION_EVIDENCE_TIER = "reference_projected_not_full_length_observed"
HASH_NOT_COMPUTED = "not_computed"
GROUP_FDR_MAX = 0.05
GROUP_DELTA_PSI_MIN = 0.10
NMD_DISTANCE_THRESHOLD_NT = 50
BAM_ALIGNMENT_SUFFIXES = (
    "_Aligned.sortedByCoord.out.bam",
    "_Aligned.sorted.bam",
    ".bam",
)
RI_COORDINATE_COLUMNS = (
    "chr",
    "strand",
    "riExonStart_0base",
    "riExonEnd",
    "upstreamES",
    "upstreamEE",
    "downstreamES",
    "downstreamEE",
)
RI_COUNT_COLUMNS = (
    "upstream_to_intron_count",
    "intron_to_downstream_count",
    "intron_count",
    "upstream_to_downstream_count",
)
ATTRIBUTE_PATTERN = re.compile(r'([A-Za-z0-9_]+) "([^"]*)"')
TRANSCRIPT_PATTERN = re.compile(r"ENST\d+(?:\.\d+)?")
RSEM_GENE_PATTERN = re.compile(r"^(ENSG\d+\.\d+(?:_PAR_Y)?)")
# =============================================================================


def stable_id(prefix: str, *values: object) -> str:
    payload = "\x1f".join(str(value) for value in values)
    encoded = base64.urlsafe_b64encode(zlib.compress(payload.encode("utf-8"), level=9)).decode(
        "ascii"
    )
    return f"{prefix}_{encoded.rstrip('=')}"


def truthy(value: object) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def integer(value: object, label: str) -> int:
    try:
        return int(str(value))
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid integer {label}: {value!r}") from error


def floating(value: object, label: str) -> float:
    try:
        return float(str(value))
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid float {label}: {value!r}") from error


def validate_unique(
    rows: Sequence[Mapping[str, object]], fields: Sequence[str], label: str
) -> None:
    seen: set[tuple[str, ...]] = set()
    for index, row in enumerate(rows, start=1):
        key = tuple(str(row.get(field, "")).strip() for field in fields)
        if any(not value for value in key):
            raise ValueError(f"Blank {label} key at row {index}: {key}")
        if key in seen:
            raise ValueError(f"Duplicate {label} key at row {index}: {key}")
        seen.add(key)


def qc_row(stage_id: str, check_id: str, passed: bool, observed: object, detail: str):
    return {
        "source_id": contracts.SOURCE_ID,
        "stage_id": stage_id,
        "check_id": check_id,
        "status": "pass" if passed else "fail",
        "observed_value": observed,
        "detail": detail,
    }


def normalize_study(value: object) -> str:
    text = str(value).strip()
    return text.zfill(2) if text.isdigit() else text.lower()


def patient_token(value: object) -> str:
    name = Path(str(value).strip()).name
    token = name.split("_", 1)[0]
    if not token:
        raise ValueError(f"Cannot derive patient token from {value!r}")
    return token


def parse_number_list(value: object, value_type: type) -> list[object | None]:
    return [
        None if token in {"", "NA", "nan", "None"} else value_type(token)
        for token in str(value).split(",")
    ]


def optional_float(value: object) -> float | None:
    text = str(value).strip()
    return None if text in {"", "NA", "nan", "None"} else float(text)


def ri_event_key(row: Mapping[str, object]) -> tuple[str, ...]:
    return (
        str(row["GeneID"]).strip('"'),
        str(row["chr"]),
        str(row["strand"]),
        str(row["upstreamEE"]),
        str(row["downstreamES"]),
    )


def ri_annotation_key(row: Mapping[str, object]) -> tuple[str, ...]:
    return tuple(str(row[column]) for column in RI_COORDINATE_COLUMNS)


def event_id_from_row(row: Mapping[str, object]) -> str:
    gene_id, chromosome, strand, upstream_end, downstream_start = ri_event_key(row)
    gene_symbol = str(row["geneSymbol"]).strip('"')
    return (
        f"{gene_symbol} [{gene_id}] {chromosome}:{int(upstream_end) + 1}-"
        f"{int(downstream_start)} ({strand}, retained-intron)"
    )


def load_formal_sample_pairs(
    path: Path,
) -> dict[str, dict[str, dict[str, str]]]:
    sample_pairs: dict[str, dict[str, dict[str, str]]] = defaultdict(dict)
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"study", "patient_id", "sample_id", "sample_role"}
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"Formal pair manifest missing columns: {sorted(missing)}")
        for row in reader:
            study = normalize_study(row["study"])
            token = patient_token(row["patient_id"])
            role = str(row["sample_role"]).strip()
            if role not in {"Tumor", "Normal"}:
                raise ValueError(f"Unsupported formal sample role: {role}")
            pair = sample_pairs[study].setdefault(
                token,
                {
                    "patient_id": token,
                    "formal_patient_id": str(row["patient_id"]).strip(),
                    "formal_tumor_sample_id": "",
                    "formal_normal_sample_id": "",
                },
            )
            if pair["formal_patient_id"] != str(row["patient_id"]).strip():
                raise ValueError(f"Conflicting formal patient identity: {study}/{token}")
            field = f"formal_{role.lower()}_sample_id"
            if pair[field]:
                raise ValueError(f"Duplicate formal {role} sample: {study}/{token}")
            pair[field] = str(row["sample_id"]).strip()
    for study, pairs in sample_pairs.items():
        for token, pair in pairs.items():
            if not pair["formal_tumor_sample_id"] or not pair["formal_normal_sample_id"]:
                raise ValueError(f"Incomplete formal sample pair: {study}/{token}")
    return {study: dict(pairs) for study, pairs in sample_pairs.items()}


def load_formal_patient_sets(path: Path) -> dict[str, set[str]]:
    return {study: set(pairs) for study, pairs in load_formal_sample_pairs(path).items()}


def sample_id_from_bam_entry(value: object) -> tuple[str, str]:
    basename = Path(str(value).strip()).name
    for suffix in BAM_ALIGNMENT_SUFFIXES:
        if basename.endswith(suffix):
            sample_id = basename[: -len(suffix)]
            if sample_id:
                return sample_id, basename
    raise ValueError("Cannot derive sample ID from BAM entry")


def read_bam_sample_order(path: Path) -> list[dict[str, object]]:
    values = [value for value in Path(path).read_text(encoding="utf-8").strip().split(",") if value]
    output = []
    for index, value in enumerate(values):
        sample_id, basename = sample_id_from_bam_entry(value)
        output.append(
            {
                "patient_id": patient_token(sample_id),
                "sample_id": sample_id,
                "bam_basename": basename,
                "entry_index_0based": index,
            }
        )
    tokens = [str(row["patient_id"]) for row in output]
    if len(tokens) != len(set(tokens)):
        raise ValueError(f"Duplicate patient token in {path}")
    sample_ids = [str(row["sample_id"]) for row in output]
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(f"Duplicate sample ID in {path}")
    return output


def study_input_root(study: str) -> Path:
    return RMATS_SOURCE_ROOT / ("COmics" if study == "comics" else study)


def study_resource_name(study: str) -> str:
    return "COmics" if normalize_study(study) == "comics" else normalize_study(study)


def rsem_gene_path(study: str, sample_id: str) -> Path:
    return RSEM_ROOT / study_resource_name(study) / f"{sample_id}.genes.results"


def normalized_rsem_gene_id(value: object) -> str:
    match = RSEM_GENE_PATTERN.match(str(value).strip())
    if match is None:
        raise ValueError(f"Cannot derive versioned ENSG ID from RSEM gene: {value!r}")
    return match.group(1)


def load_paired_gene_tpm(
    sample_pairs_by_study: Mapping[str, Sequence[Mapping[str, object]]],
    required_gene_ids: set[str],
) -> dict[tuple[str, str], dict[str, float]]:
    """Load exact versioned-gene Tumor and Normal TPM once per registered sample."""
    output: dict[tuple[str, str], dict[str, float]] = {}
    for study, sample_pairs in sample_pairs_by_study.items():
        for pair in sample_pairs:
            tumor_path = Path(str(pair["tumor_rsem_gene_path"]))
            normal_path = Path(str(pair["normal_rsem_gene_path"]))
            if not tumor_path.is_file() or not normal_path.is_file():
                raise FileNotFoundError(
                    f"Missing exact RSEM sample mapping for {study}/{pair['patient_id']}"
                )
            for sample_role, sample_id, path in (
                ("Tumor", str(pair["tumor_sample_id"]), tumor_path),
                ("Normal", str(pair["normal_sample_id"]), normal_path),
            ):
                try:
                    table = pd.read_csv(
                        path,
                        sep="\t",
                        usecols=["gene_id", "TPM"],
                        dtype=str,
                        keep_default_na=False,
                    )
                except ValueError as error:
                    raise ValueError(
                        f"RSEM gene table must contain gene_id and TPM: {path}"
                    ) from error
                raw_gene_ids = table["gene_id"].astype(str).str.strip()
                normalized_gene_ids = raw_gene_ids.str.extract(RSEM_GENE_PATTERN, expand=False)
                if raw_gene_ids.eq("").any() or normalized_gene_ids.isna().any():
                    raise ValueError(f"RSEM gene table has an invalid gene ID: {path}")
                table["gene_id"] = normalized_gene_ids
                table = table.loc[table["gene_id"].isin(required_gene_ids)].copy()
                if table["gene_id"].duplicated().any():
                    duplicate = table.loc[table["gene_id"].duplicated(), "gene_id"].iloc[0]
                    raise ValueError(f"Duplicate normalized RSEM gene ID {duplicate}: {path}")
                try:
                    table["TPM"] = pd.to_numeric(table["TPM"], errors="raise").astype(float)
                except (TypeError, ValueError) as error:
                    raise ValueError(f"Invalid RSEM TPM value in {path}") from error
                if not table["TPM"].map(math.isfinite).all() or table["TPM"].lt(0).any():
                    raise ValueError(f"RSEM TPM must be finite and nonnegative: {path}")
                selected = dict(table.loc[:, ["gene_id", "TPM"]].itertuples(index=False, name=None))
                missing_genes = required_gene_ids - set(selected)
                if missing_genes:
                    examples = sorted(missing_genes)[:5]
                    raise ValueError(
                        f"RSEM {sample_role} sample lacks required versioned genes "
                        f"{examples}: {path}"
                    )
                key = (study, sample_id)
                if key in output:
                    raise ValueError(f"Duplicate {sample_role} RSEM sample mapping: {key}")
                output[key] = selected
    return output


def load_annotation_keys(path: Path) -> set[tuple[str, ...]]:
    keys: set[tuple[str, ...]] = set()
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(RI_COORDINATE_COLUMNS) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"RI annotation file missing columns: {sorted(missing)}")
        for row in reader:
            key = ri_annotation_key(row)
            if key in keys:
                raise ValueError(f"Duplicate RI annotation key: {key}")
            keys.add(key)
    return keys


def annotation_class(
    row: Mapping[str, object],
    novel_junctions: set[tuple[str, ...]],
    novel_splice_sites: set[tuple[str, ...]],
) -> str:
    key = ri_annotation_key(row)
    if key in novel_splice_sites:
        return "novel_splice_site"
    if key in novel_junctions:
        return "novel_junction"
    return "annotated_intron"


def group_discovery_pass(row: Mapping[str, object]) -> tuple[bool, str]:
    fdr = optional_float(row["FDR"])
    delta = optional_float(row["IncLevelDifference"])
    if fdr is None or delta is None:
        return False, "paired_group_statistic_not_evaluable"
    if fdr > GROUP_FDR_MAX:
        return False, "paired_fdr_above_threshold"
    if delta < GROUP_DELTA_PSI_MIN:
        return False, "tumor_retention_delta_psi_below_threshold"
    return True, "paired_fdr_and_delta_psi_pass"


def patient_evidence_rows(
    study: str,
    event_id: str,
    source_record_id: str,
    sample_pairs: Sequence[Mapping[str, object]],
    row: Mapping[str, object],
    gene_tpm_by_sample: Mapping[tuple[str, str], Mapping[str, float]],
) -> list[dict[str, object]]:
    sample_count = len(sample_pairs)
    vectors: dict[str, list[object | None]] = {}
    for column in (
        "IJC_SAMPLE_1",
        "SJC_SAMPLE_1",
        "IJC_SAMPLE_2",
        "SJC_SAMPLE_2",
    ):
        vectors[column] = parse_number_list(row[column], int)
        if len(vectors[column]) != sample_count:
            raise ValueError(f"{column} length differs from patient order")
    for column in ("IncLevel1", "IncLevel2"):
        vectors[column] = parse_number_list(row[column], float)
        if len(vectors[column]) != sample_count:
            raise ValueError(f"{column} length differs from patient order")
    for column in RI_COUNT_COLUMNS:
        vectors[column] = parse_number_list(row[column], int)
        if len(vectors[column]) != sample_count * 2:
            raise ValueError(f"{column} must retain Tumor-then-Normal order")

    output: list[dict[str, object]] = []
    gene_id = str(row["GeneID"]).strip('"')
    for index, sample_pair in enumerate(sample_pairs):
        patient_id = str(sample_pair["patient_id"])
        tumor_psi = vectors["IncLevel1"][index]
        normal_psi = vectors["IncLevel2"][index]
        evaluable_paired = tumor_psi is not None and normal_psi is not None
        evaluable_tumor_only = tumor_psi is not None and normal_psi is None
        delta = None if not evaluable_paired else float(tumor_psi) - float(normal_psi)
        normal_index = sample_count + index
        tumor_ijc = vectors["IJC_SAMPLE_1"][index]
        tumor_sjc = vectors["SJC_SAMPLE_1"][index]
        normal_ijc = vectors["IJC_SAMPLE_2"][index]
        normal_sjc = vectors["SJC_SAMPLE_2"][index]
        tumor_up = vectors["upstream_to_intron_count"][index]
        tumor_down = vectors["intron_to_downstream_count"][index]
        tumor_body = vectors["intron_count"][index]
        tumor_spliced = vectors["upstream_to_downstream_count"][index]
        normal_up = vectors["upstream_to_intron_count"][normal_index]
        normal_down = vectors["intron_to_downstream_count"][normal_index]
        normal_body = vectors["intron_count"][normal_index]
        normal_spliced = vectors["upstream_to_downstream_count"][normal_index]
        count_support = (
            tumor_ijc,
            tumor_sjc,
            normal_ijc,
            normal_sjc,
            tumor_up,
            tumor_down,
            tumor_body,
        )
        if any(value is None for value in count_support):
            raise ValueError(f"Missing RI count for {study}/{event_id}")
        tumor_depth = int(tumor_ijc) + int(tumor_sjc)
        normal_depth = int(normal_ijc) + int(normal_sjc)
        minimum_depth_evaluable = bool(
            evaluable_paired and tumor_depth >= 10 and normal_depth >= 10
        )
        tumor_tpm = gene_tpm_by_sample[(study, str(sample_pair["tumor_sample_id"]))][gene_id]
        normal_tpm = gene_tpm_by_sample[(study, str(sample_pair["normal_sample_id"]))][gene_id]
        tumor_gene_expression_pass = bool(tumor_tpm > contracts.TUMOR_GENE_TPM_MIN_EXCLUSIVE)
        tumor_gene_status = (
            "tumor_gene_tpm_gt_10" if tumor_gene_expression_pass else "tumor_gene_tpm_le_10"
        )
        normal_gene_status = (
            "normal_gene_tpm_lt_1"
            if normal_tpm < contracts.NORMAL_GENE_TPM_MAX_EXCLUSIVE
            else "normal_gene_tpm_ge_1"
        )
        if normal_psi is None and (int(normal_ijc) != 0 or int(normal_sjc) != 0):
            raise ValueError(f"Normal PSI NA with nonzero IJC/SJC: {study}/{patient_id}/{event_id}")
        if not evaluable_paired:
            fold_value: object = ""
            fold_pass = False
        elif float(normal_psi) == 0.0:
            fold_value = "inf"
            fold_pass = True
        else:
            fold_value = float(tumor_psi) / float(normal_psi)
            fold_pass = float(fold_value) >= contracts.PAIRED_PSI_FOLD_MIN
        tumor_support = bool(
            tumor_psi is not None
            and float(tumor_psi) >= contracts.TUMOR_PSI_MIN
            and int(tumor_ijc) >= contracts.TUMOR_IJC_MIN
            and tumor_depth >= contracts.TUMOR_DEPTH_MIN
            and int(tumor_up) >= contracts.RI_COMPONENT_COUNT_MIN
            and int(tumor_down) >= contracts.RI_COMPONENT_COUNT_MIN
            and int(tumor_body) >= contracts.RI_COMPONENT_COUNT_MIN
        )
        paired_enriched_without_tpm = bool(
            evaluable_paired
            and tumor_support
            and normal_depth >= contracts.NORMAL_DEPTH_MIN
            and delta is not None
            and delta >= contracts.PAIRED_DELTA_PSI_MIN
            and fold_pass
        )
        paired_enriched = bool(paired_enriched_without_tpm and tumor_gene_expression_pass)
        high_support = bool(
            paired_enriched
            and tumor_depth >= contracts.HIGH_SUPPORT_DEPTH_MIN
            and normal_depth >= contracts.HIGH_SUPPORT_DEPTH_MIN
        )
        paired_exclusive = bool(
            paired_enriched
            and tumor_depth >= contracts.HIGH_SUPPORT_DEPTH_MIN
            and normal_depth >= contracts.NORMAL_EXCLUSIVE_DEPTH_MIN
            and float(normal_psi) < contracts.NORMAL_EXCLUSIVE_PSI_MAX
        )
        tumor_only_without_tpm = bool(
            evaluable_tumor_only
            and tumor_support
            and int(normal_ijc) == 0
            and int(normal_sjc) == 0
            and normal_tpm < contracts.NORMAL_GENE_TPM_MAX_EXCLUSIVE
        )
        tumor_only = bool(tumor_only_without_tpm and tumor_gene_expression_pass)
        qualified = bool(paired_enriched or tumor_only)
        if paired_enriched:
            carrier_route = "paired_enriched"
            reason = "qualified_paired_enriched_RI_carrier"
        elif tumor_only:
            carrier_route = "tumor_only_expression"
            reason = "qualified_tumor_only_expression_RI_carrier"
        elif (
            paired_enriched_without_tpm or tumor_only_without_tpm
        ) and not tumor_gene_expression_pass:
            carrier_route = "not_positive"
            reason = "tumor_gene_tpm_not_gt_10"
        elif tumor_psi is None:
            carrier_route = "not_evaluable"
            reason = "tumor_psi_not_evaluable"
        elif evaluable_tumor_only and normal_tpm >= contracts.NORMAL_GENE_TPM_MAX_EXCLUSIVE:
            carrier_route = "not_positive"
            reason = "normal_gene_expressed_but_RI_not_quantifiable"
        elif evaluable_tumor_only:
            carrier_route = "not_positive"
            reason = "tumor_only_RI_support_below_threshold"
        else:
            carrier_route = "not_positive"
            reason = "paired_RI_support_below_threshold"
        output.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "study": study,
                "patient_id": patient_id,
                "formal_patient_id": sample_pair["formal_patient_id"],
                "tumor_sample_id": sample_pair["tumor_sample_id"],
                "normal_sample_id": sample_pair["normal_sample_id"],
                "tumor_bam_basename": sample_pair["tumor_bam_basename"],
                "normal_bam_basename": sample_pair["normal_bam_basename"],
                "b1_entry_index_0based": sample_pair["b1_entry_index_0based"],
                "b2_entry_index_0based": sample_pair["b2_entry_index_0based"],
                "sample_id_source": sample_pair["sample_id_source"],
                "event_id": event_id,
                "source_record_id": source_record_id,
                "evaluable_pair": bool(evaluable_paired or evaluable_tumor_only),
                "evaluable_paired": evaluable_paired,
                "evaluable_tumor_only_expression": evaluable_tumor_only,
                "minimum_depth_evaluable": minimum_depth_evaluable,
                "patient_paired_enriched": paired_enriched,
                "paired_enriched_high_support": high_support,
                "patient_tumor_only_expression": tumor_only,
                "paired_normal_exclusive": paired_exclusive,
                "qualified_ri_carrier": qualified,
                "carrier_route": carrier_route,
                "tumor_psi": tumor_psi,
                "normal_psi": normal_psi,
                "normal_psi_status": ("available" if normal_psi is not None else "not_evaluable"),
                "paired_delta_psi": delta,
                "psi_fold_enrichment": fold_value,
                "tumor_ijc": tumor_ijc,
                "tumor_sjc": tumor_sjc,
                "normal_ijc": normal_ijc,
                "normal_sjc": normal_sjc,
                "tumor_informative_depth": tumor_depth,
                "normal_informative_depth": normal_depth,
                "tumor_gene_tpm": tumor_tpm,
                "tumor_rsem_gene_path": sample_pair["tumor_rsem_gene_path"],
                "tumor_gene_expression_status": tumor_gene_status,
                "tumor_gene_expression_pass": tumor_gene_expression_pass,
                "normal_gene_tpm": normal_tpm,
                "normal_rsem_gene_path": sample_pair["normal_rsem_gene_path"],
                "normal_gene_expression_status": normal_gene_status,
                "tumor_upstream_to_intron_count": tumor_up,
                "tumor_intron_to_downstream_count": tumor_down,
                "tumor_intron_count": tumor_body,
                "tumor_upstream_to_downstream_count": tumor_spliced,
                "normal_upstream_to_intron_count": normal_up,
                "normal_intron_to_downstream_count": normal_down,
                "normal_intron_count": normal_body,
                "normal_upstream_to_downstream_count": normal_spliced,
                "qc_reason": reason,
            }
        )
    return output


def raw_s0_tables(studies: Sequence[str], pan_cohort_id: str):
    formal_sample_pairs = load_formal_sample_pairs(FORMAL_PAIR_MANIFEST)
    formal_sets = {study: set(pairs) for study, pairs in formal_sample_pairs.items()}
    roots = {study: study_input_root(study) for study in studies}
    discovered: set[tuple[str, ...]] = set()
    identity: dict[tuple[str, ...], dict[str, object]] = {}
    class_priority = {
        "annotated_intron": 0,
        "novel_junction": 1,
        "novel_splice_site": 2,
    }
    for study, root in roots.items():
        novel_junctions = load_annotation_keys(root / "fromGTF.novelJunction.RI.txt")
        novel_splice_sites = load_annotation_keys(root / "fromGTF.novelSpliceSite.RI.txt")
        with (root / "RI.MATS.JC.txt").open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                passed, _reason = group_discovery_pass(row)
                if not passed:
                    continue
                key = ri_event_key(row)
                discovered.add(key)
                record = identity.setdefault(
                    key,
                    {
                        "event_id": event_id_from_row(row),
                        "gene_id": key[0],
                        "gene_symbol": str(row["geneSymbol"]).strip('"'),
                        "chromosome": key[1],
                        "strand": key[2],
                        "intron_start_1based": int(key[3]) + 1,
                        "intron_end_1based": int(key[4]),
                        "annotation_classes": set(),
                    },
                )
                record["annotation_classes"].add(
                    annotation_class(row, novel_junctions, novel_splice_sites)
                )

    source_rows: list[dict[str, object]] = []
    patient_rows: list[dict[str, object]] = []
    sample_pair_rows: list[dict[str, object]] = []
    for study, root in roots.items():
        tumor_samples = read_bam_sample_order(root / "b1.txt")
        normal_samples = read_bam_sample_order(root / "b2.txt")
        tumor_order = [str(row["patient_id"]) for row in tumor_samples]
        normal_order = [str(row["patient_id"]) for row in normal_samples]
        if tumor_order != normal_order or len(tumor_samples) != len(normal_samples):
            raise ValueError(f"{study}: Tumor/Normal patient order differs")
        if set(tumor_order) != formal_sets[study]:
            raise ValueError(f"{study}: rMATS patients differ from formal manifest")
        sample_pairs = []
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
            }
            sample_pairs.append(pair)
            sample_pair_rows.append(
                {
                    "source_id": contracts.SOURCE_ID,
                    "source_subtype": contracts.SOURCE_SUBTYPE,
                    "study": study,
                    **pair,
                }
            )
        novel_junctions = load_annotation_keys(root / "fromGTF.novelJunction.RI.txt")
        novel_splice_sites = load_annotation_keys(root / "fromGTF.novelSpliceSite.RI.txt")
        observed: set[tuple[str, ...]] = set()
        with (root / "RI.MATS.JC.txt").open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = ri_event_key(row)
                if key not in discovered:
                    continue
                if key in observed:
                    raise ValueError(f"{study}: duplicate RI event key {key}")
                observed.add(key)
                event_id = str(identity[key]["event_id"])
                current_class = annotation_class(row, novel_junctions, novel_splice_sites)
                identity[key]["annotation_classes"].add(current_class)
                passed, reason = group_discovery_pass(row)
                source_id = stable_id("RISRC", study, row["ID"], *key)
                source_rows.append(
                    {
                        "source_id": contracts.SOURCE_ID,
                        "source_subtype": contracts.SOURCE_SUBTYPE,
                        "source_record_id": source_id,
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
                        "paired_pvalue": optional_float(row.get("PValue", "")),
                        "paired_fdr": optional_float(row["FDR"]),
                        "group_delta_psi": optional_float(row["IncLevelDifference"]),
                        "group_discovery_pass": passed,
                        "group_discovery_reason": reason,
                        "rmats_version": "registered_per_study_metadata_required",
                        "prediction_boundary": "paired_RNA_splicing_evidence_not_translation",
                    }
                )
                patient_rows.extend(
                    patient_evidence_rows(study, event_id, source_id, sample_pairs, row)
                )

    study_groups: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    pan_groups: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in patient_rows:
        study_groups[(str(row["study"]), str(row["event_id"]))].append(row)
        pan_groups[str(row["event_id"])].append(row)
    frequency_rows: list[dict[str, object]] = []
    for (study, event_id), rows in sorted(study_groups.items()):
        n_evaluable = sum(truthy(row["evaluable_pair"]) for row in rows)
        n_positive = sum(truthy(row["qualified_ri_carrier"]) for row in rows)
        frequency_rows.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "event_id": event_id,
                "cohort_id": study,
                "n_positive": n_positive,
                "n_evaluable": n_evaluable,
                "frequency": n_positive / n_evaluable if n_evaluable else "",
                "frequency_level": "patient_level_study",
                "deduplication_unit": "study_patient_id",
                "frequency_formula": "n_positive/n_evaluable",
            }
        )
    membership_rows: list[dict[str, object]] = []
    identity_by_event = {str(value["event_id"]): value for value in identity.values()}
    for event_id, rows in sorted(pan_groups.items()):
        n_evaluable = sum(truthy(row["evaluable_pair"]) for row in rows)
        n_positive = len(
            {
                (str(row["study"]), str(row["patient_id"]))
                for row in rows
                if truthy(row["qualified_ri_carrier"])
            }
        )
        frequency = n_positive / n_evaluable if n_evaluable else None
        source_classes = {
            str(row["annotation_class"]) for row in source_rows if str(row["event_id"]) == event_id
        }
        resolved_class = max(source_classes, key=lambda value: class_priority[value])
        event = identity_by_event[event_id]
        frequency_rows.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "event_id": event_id,
                "cohort_id": pan_cohort_id,
                "n_positive": n_positive,
                "n_evaluable": n_evaluable,
                "frequency": "" if frequency is None else frequency,
                "frequency_level": "patient_level_pan_study_pooled",
                "deduplication_unit": "study_patient_id",
                "frequency_formula": "sum(n_positive_study)/sum(n_evaluable_study)",
            }
        )
        membership_rows.append(
            {
                **{key: value for key, value in event.items() if key != "annotation_classes"},
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "annotation_class": resolved_class,
                "n_positive": n_positive,
                "n_evaluable": n_evaluable,
                "frequency": "" if frequency is None else frequency,
            }
        )
    qc = [
        {
            "check_id": "discovery_event_union_nonempty",
            "status": "pass" if discovered else "fail",
            "observed": len(discovered),
            "expected": ">0",
        },
        {
            "check_id": "patient_frequency_denominator_nonzero",
            "status": (
                "pass"
                if all(integer(row["n_evaluable"], "n_evaluable") > 0 for row in membership_rows)
                else "fail"
            ),
            "observed": sum(
                integer(row["n_evaluable"], "n_evaluable") == 0 for row in membership_rows
            ),
            "expected": 0,
        },
    ]
    return {
        "source_records": source_rows,
        "patient_evidence": patient_rows,
        "sample_pairs": sample_pair_rows,
        "event_frequency": frequency_rows,
        "event_membership": membership_rows,
        "qc": qc,
    }


def build_s0_tables(studies: tuple[str, ...], pan_cohort_id: str):
    """Parse RI evidence, then materialize explicit study TSAS rows."""
    normalized = tuple(normalize_study(study) for study in studies)
    unknown = set(normalized) - set(SUPPORTED_STUDIES)
    if not normalized or unknown:
        raise ValueError(f"Unsupported RI studies: {sorted(unknown)}")
    tables = raw_s0_tables(normalized, pan_cohort_id)

    formal_sets = load_formal_patient_sets(FORMAL_PAIR_MANIFEST)
    registered_pairs = {study: len(formal_sets[study]) for study in normalized}
    frequency_by_key = {
        (str(row["cohort_id"]), str(row["event_id"])): row
        for row in tables["event_frequency"]
        if str(row["cohort_id"]) in normalized
    }
    source_by_key = {
        (str(row["study"]), str(row["event_id"])): row for row in tables["source_records"]
    }
    study_rows: list[dict[str, object]] = []
    for key, source in sorted(source_by_key.items()):
        study, event_id = key
        frequency = frequency_by_key[key]
        n_positive = integer(frequency["n_positive"], "n_positive")
        n_evaluable = integer(frequency["n_evaluable"], "n_evaluable")
        n_registered = registered_pairs[study]
        group_pass = truthy(source["group_discovery_pass"])
        study_rows.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "study": study,
                "event_id": event_id,
                "annotation_class": source["annotation_class"],
                "paired_fdr": source["paired_fdr"],
                "group_delta_psi": source["group_delta_psi"],
                "group_discovery_pass": group_pass,
                "group_discovery_reason": source["group_discovery_reason"],
                "n_positive": n_positive,
                "n_evaluable": n_evaluable,
                "n_registered_pairs": n_registered,
                "frequency": n_positive / n_evaluable if n_evaluable else "",
                "evaluable_fraction": (n_evaluable / n_registered if n_registered else ""),
                "study_tsas_event": bool(group_pass and n_positive > 0),
            }
        )

    study_by_event: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in study_rows:
        study_by_event[str(row["event_id"])].append(row)
    total_registered = sum(registered_pairs.values())
    membership_rows: list[dict[str, object]] = []
    for original in tables["event_membership"]:
        event_id = str(original["event_id"])
        study_evidence = study_by_event[event_id]
        n_positive = integer(original["n_positive"], "pan n_positive")
        n_evaluable = integer(original["n_evaluable"], "pan n_evaluable")
        frequency = n_positive / n_evaluable if n_evaluable else None
        any_tsas = any(truthy(row["study_tsas_event"]) for row in study_evidence)
        retained = bool(
            original["annotation_class"] == "annotated_intron"
            and any_tsas
            and frequency is not None
            and frequency >= contracts.PAN_FREQUENCY_MIN
        )
        if retained:
            reason = "annotated_pan_frequency_ge_0_10"
        elif original["annotation_class"] != "annotated_intron":
            reason = "novel_splice_structure_audit_only"
        elif not any_tsas:
            reason = "no_study_level_tsas_event"
        elif frequency is None:
            reason = "pan_frequency_not_evaluable"
        else:
            reason = "pan_frequency_below_0_10"
        membership_rows.append(
            {
                "source_id": contracts.SOURCE_ID,
                "source_subtype": contracts.SOURCE_SUBTYPE,
                "event_id": event_id,
                "gene_id": original["gene_id"],
                "gene_symbol": original["gene_symbol"],
                "chromosome": original["chromosome"],
                "strand": original["strand"],
                "intron_start_1based": original["intron_start_1based"],
                "intron_end_1based": original["intron_end_1based"],
                "annotation_class": original["annotation_class"],
                "n_positive": n_positive,
                "n_evaluable": n_evaluable,
                "n_registered_pairs": total_registered,
                "frequency": "" if frequency is None else frequency,
                "evaluable_fraction": (n_evaluable / total_registered if total_registered else ""),
                "n_studies_observed": len(study_evidence),
                "n_studies_evaluable": sum(
                    integer(row["n_evaluable"], "study n_evaluable") > 0 for row in study_evidence
                ),
                "n_studies_group_pass": sum(
                    truthy(row["group_discovery_pass"]) for row in study_evidence
                ),
                "n_studies_positive": sum(
                    integer(row["n_positive"], "study n_positive") > 0 for row in study_evidence
                ),
                "any_paired_group_discovery_pass": any_tsas,
                "retained_for_ri_s1": retained,
                "membership_reason": reason,
            }
        )

    positive_sample_rows = [
        {column: row[column] for column in contracts.S0_POSITIVE_SAMPLE_MAPPING_COLUMNS}
        for row in tables["patient_evidence"]
        if truthy(row["qualified_ri_carrier"])
    ]
    validate_unique(tables["sample_pairs"], ("study", "patient_id"), "sample pair")
    validate_unique(
        tables["patient_evidence"],
        ("study", "event_id", "patient_id"),
        "patient evidence",
    )
    validate_unique(
        positive_sample_rows,
        ("study", "event_id", "patient_id"),
        "positive sample mapping",
    )
    validate_unique(study_rows, ("study", "event_id"), "study TSAS")
    validate_unique(membership_rows, ("source_id", "event_id"), "RI membership")
    qc_rows = [
        *[
            qc_row(
                "S0",
                str(row["check_id"]),
                str(row["status"]) == "pass",
                row["observed"],
                f"expected={row['expected']}",
            )
            for row in tables["qc"]
        ],
        qc_row(
            "S0",
            "study_tsas_key_unique",
            True,
            len(study_rows),
            "one row per study and exact retained-intron event",
        ),
        qc_row(
            "S0",
            "pan_frequency_recomputed_from_counts",
            all(
                not str(row["frequency"]).strip()
                or abs(
                    floating(row["frequency"], "frequency")
                    - integer(row["n_positive"], "n_positive")
                    / integer(row["n_evaluable"], "n_evaluable")
                )
                < 1e-12
                for row in membership_rows
                if integer(row["n_evaluable"], "n_evaluable") > 0
            ),
            len(membership_rows),
            "pan frequency equals sum-positive divided by sum-evaluable",
        ),
        qc_row(
            "S0",
            "b1_b2_sample_pair_mapping_complete",
            len(tables["sample_pairs"]) == total_registered
            and all(
                str(row["formal_patient_id"]).strip()
                and str(row["tumor_sample_id"]).strip()
                and str(row["normal_sample_id"]).strip()
                for row in tables["sample_pairs"]
            ),
            f"mapped={len(tables['sample_pairs'])};registered={total_registered}",
            "b1/b2 basenames map every registered patient to Tumor and Normal sample IDs",
        ),
        qc_row(
            "S0",
            "positive_sample_mapping_closure",
            len(positive_sample_rows)
            == sum(truthy(row["qualified_ri_carrier"]) for row in tables["patient_evidence"])
            and all(
                row["sample_id_source"]
                == "b1_b2_basename_alignment_suffix_removed;absolute_path_not_validated"
                for row in positive_sample_rows
            ),
            len(positive_sample_rows),
            "every TSAS-positive patient-event has an explicit b1 Tumor and b2 Normal sample mapping",
        ),
    ]
    return {
        **tables,
        "study_tsas": study_rows,
        "event_membership": membership_rows,
        "positive_sample_mapping": positive_sample_rows,
        "qc": qc_rows,
    }


def parse_gtf_attributes(text: str) -> dict[str, str]:
    return {key: value for key, value in ATTRIBUTE_PATTERN.findall(text)}


def transcript_order(rows: Sequence[Mapping[str, object]], strand: str):
    return sorted(
        (dict(row) for row in rows),
        key=lambda row: (integer(row["start"], "start"), integer(row["end"], "end")),
        reverse=strand == "-",
    )


def load_transcript_models(gtf_path: Path, selected_gene_ids: set[str]):
    models: dict[str, dict[str, object]] = {}
    with Path(gtf_path).open("r", encoding="utf-8") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] not in {"transcript", "exon", "CDS"}:
                continue
            attributes = parse_gtf_attributes(fields[8])
            gene_id = attributes.get("gene_id", "")
            transcript_id = attributes.get("transcript_id", "")
            if gene_id not in selected_gene_ids or not transcript_id:
                continue
            transcript_type = attributes.get(
                "transcript_type", attributes.get("transcript_biotype", "")
            )
            gene_type = attributes.get("gene_type", attributes.get("gene_biotype", ""))
            model = models.setdefault(
                transcript_id,
                {
                    "transcript_id": transcript_id,
                    "gene_id": gene_id,
                    "gene_symbol": attributes.get("gene_name", ""),
                    "chromosome": fields[0],
                    "strand": fields[6],
                    "transcript_type": transcript_type,
                    "gene_type": gene_type,
                    "exons": [],
                    "cds": [],
                },
            )
            if fields[2] == "transcript":
                model["transcript_type"] = transcript_type
                model["gene_type"] = gene_type
            else:
                segment = {
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "phase": fields[7],
                    "feature": fields[2],
                    "feature_number": attributes.get("exon_number", ""),
                }
                model["exons" if fields[2] == "exon" else "cds"].append(segment)
    valid: dict[str, dict[str, object]] = {}
    for transcript_id, model in models.items():
        if model["strand"] not in {"+", "-"}:
            continue
        if model["gene_type"] != "protein_coding" or model["transcript_type"] != "protein_coding":
            continue
        if not model["exons"] or not model["cds"]:
            continue
        model["exons"] = transcript_order(model["exons"], str(model["strand"]))
        model["cds"] = transcript_order(model["cds"], str(model["strand"]))
        first_phase = str(model["cds"][0]["phase"])
        if first_phase not in {"0", "1", "2"}:
            continue
        model["first_cds_phase"] = int(first_phase)
        valid[transcript_id] = model
    return valid


def exact_retained_intron_pair(
    model: Mapping[str, object], intron_start_1based: int, intron_end_1based: int
):
    exons = sorted(
        model["exons"],
        key=lambda exon: (
            integer(exon["start"], "exon start"),
            integer(exon["end"], "exon end"),
        ),
    )
    matches = [
        (left, right)
        for left, right in zip(exons, exons[1:])
        if integer(left["end"], "left exon end") == intron_start_1based - 1
        and integer(right["start"], "right exon start") == intron_end_1based + 1
    ]
    if len(matches) > 1:
        raise ValueError(f"Multiple exact RI exon pairs in {model['transcript_id']}")
    return matches[0] if matches else None


def compatible_models(event: Mapping[str, object], models: Mapping[str, Mapping[str, object]]):
    output = []
    for model in models.values():
        if (
            str(model["gene_id"]) != str(event["gene_id"])
            or str(model["chromosome"]) != str(event["chromosome"])
            or str(model["strand"]) != str(event["strand"])
        ):
            continue
        if exact_retained_intron_pair(
            model,
            integer(event["intron_start_1based"], "intron start"),
            integer(event["intron_end_1based"], "intron end"),
        ):
            output.append(model)
    return sorted(output, key=lambda model: str(model["transcript_id"]))


def build_transcript_segments(
    model: Mapping[str, object],
    intron_start_1based: int,
    intron_end_1based: int,
    retain_intron: bool,
):
    pair = exact_retained_intron_pair(model, intron_start_1based, intron_end_1based)
    if pair is None:
        raise ValueError("Transcript lacks the exact retained intron")
    genomic_left, genomic_right = pair
    insert_after = genomic_left if model["strand"] == "+" else genomic_right
    segments = []
    for exon in model["exons"]:
        segments.append(
            {
                "start": integer(exon["start"], "exon start"),
                "end": integer(exon["end"], "exon end"),
                "feature": "exon",
                "feature_number": exon.get("feature_number", ""),
            }
        )
        if retain_intron and exon is insert_after:
            segments.append(
                {
                    "start": intron_start_1based,
                    "end": intron_end_1based,
                    "feature": "retained_intron",
                    "feature_number": "RI",
                }
            )
    return segments


def fetch_oriented_segment(
    chromosome: str,
    segment: Mapping[str, object],
    strand: str,
    fetch_sequence,
) -> str:
    start1 = integer(segment["start"], "segment start")
    end1 = integer(segment["end"], "segment end")
    sequence = str(fetch_sequence(chromosome, start1 - 1, end1)).upper()
    if len(sequence) != end1 - start1 + 1:
        raise ValueError("Reference FASTA segment length mismatch")
    if set(sequence).difference("ACGTN"):
        raise ValueError("Reference FASTA segment contains invalid DNA")
    return str(Seq(sequence).reverse_complement()) if strand == "-" else sequence


def assemble_transcript(model: Mapping[str, object], segments, fetch_sequence):
    parts = []
    normalized = []
    offset0 = 0
    for index, segment in enumerate(segments, start=1):
        sequence = fetch_oriented_segment(
            str(model["chromosome"]), segment, str(model["strand"]), fetch_sequence
        )
        row = dict(segment)
        row.update(
            {
                "segment_index_1based": index,
                "transcript_start0": offset0,
                "transcript_end0": offset0 + len(sequence),
                "segment_length_nt": len(sequence),
            }
        )
        normalized.append(row)
        parts.append(sequence)
        offset0 += len(sequence)
    return "".join(parts), normalized


def transcript_offset_for_coordinate(segments, coordinate: int, strand: str):
    for segment in segments:
        start = integer(segment["start"], "segment start")
        end = integer(segment["end"], "segment end")
        if start <= coordinate <= end:
            local = coordinate - start if strand == "+" else end - coordinate
            return integer(segment["transcript_start0"], "segment transcript start") + local
    return None


def genomic_coordinate_for_transcript_offset(segments, offset0: int, strand: str):
    for segment in segments:
        start0 = integer(segment["transcript_start0"], "segment start")
        end0 = integer(segment["transcript_end0"], "segment end")
        if start0 <= offset0 < end0:
            local = offset0 - start0
            return (
                integer(segment["start"], "genomic start") + local
                if strand == "+"
                else integer(segment["end"], "genomic end") - local
            )
    return None


def cds_coordinates(model: Mapping[str, object]) -> tuple[int, int]:
    cds = list(model["cds"])
    phase = integer(model["first_cds_phase"], "first CDS phase")
    if model["strand"] == "+":
        return integer(cds[0]["start"], "CDS start") + phase, integer(cds[-1]["end"], "CDS end")
    return integer(cds[0]["end"], "CDS end") - phase, integer(cds[-1]["start"], "CDS start")


def translate_from_annotated_start(transcript_nt: str, start0: int):
    sequence = str(transcript_nt).upper()
    if start0 < 0 or start0 + 3 > len(sequence) or sequence[start0 : start0 + 3] != "ATG":
        return {
            "status": "start_codon_disrupted",
            "protein": "",
            "coding_nt": "",
            "stop_codon_start0": None,
            "stop_codon_end0": None,
            "termination_status": "not_translated",
        }
    usable = ((len(sequence) - start0) // 3) * 3
    frame_nt = sequence[start0 : start0 + usable]
    translated = str(Seq(frame_nt).translate())
    stop_index = translated.find("*")
    protein = translated if stop_index < 0 else translated[:stop_index]
    if set(protein).difference(contracts.STANDARD_AMINO_ACIDS):
        raise ValueError("Translated ORF contains non-standard amino acids")
    stop_start0 = None if stop_index < 0 else start0 + stop_index * 3
    return {
        "status": "translated",
        "protein": protein,
        "coding_nt": frame_nt if stop_index < 0 else frame_nt[: stop_index * 3],
        "stop_codon_start0": stop_start0,
        "stop_codon_end0": None if stop_start0 is None else stop_start0 + 3,
        "termination_status": "nonstop_orf" if stop_start0 is None else "complete_stop",
    }


def novel_region(wt_protein: str, mut_protein: str, frame_status: str):
    prefix = 0
    while (
        prefix < min(len(wt_protein), len(mut_protein))
        and wt_protein[prefix] == mut_protein[prefix]
    ):
        prefix += 1
    if frame_status == "frameshift":
        return {
            "start0": prefix,
            "end0": len(mut_protein),
            "class": "frameshift_neoorf",
        }
    suffix = 0
    maximum = min(len(wt_protein) - prefix, len(mut_protein) - prefix)
    while suffix < maximum and wt_protein[-suffix - 1] == mut_protein[-suffix - 1]:
        suffix += 1
    end0 = len(mut_protein) - suffix
    return {
        "start0": prefix,
        "end0": end0,
        "class": "in_frame_novel_junction" if end0 == prefix else "in_frame_novel_aa",
    }


def mutant_exon_junction_offsets(segments, strand: str):
    junctions = []
    for left, right in zip(segments, segments[1:]):
        contiguous = (
            integer(left["end"], "left end") + 1 == integer(right["start"], "right start")
            if strand == "+"
            else integer(left["start"], "left start") - 1 == integer(right["end"], "right end")
        )
        if not contiguous:
            junctions.append(integer(left["transcript_end0"], "transcript end"))
    return tuple(sorted(set(junctions)))


def nmd_prediction(ptc_stop_end0, ptc_stop_start0, junction_offsets):
    if ptc_stop_end0 is None:
        return "No_PTC", max(junction_offsets) if junction_offsets else None
    if not junction_offsets:
        return "NMD_Escape_single_exon_or_no_downstream_EJC", None
    last = max(junction_offsets)
    if ptc_stop_start0 is not None and ptc_stop_start0 >= last:
        return "NMD_Escape_last_exon", last
    if last - ptc_stop_end0 <= NMD_DISTANCE_THRESHOLD_NT:
        return "NMD_Escape_within_50nt", last
    return "NMD_trigger", last


def build_ri_context(event, model, reference_protein: str, fetch_sequence):
    intron_start = integer(event["intron_start_1based"], "intron start")
    intron_end = integer(event["intron_end_1based"], "intron end")
    wt_nt, wt_segments = assemble_transcript(
        model,
        build_transcript_segments(model, intron_start, intron_end, False),
        fetch_sequence,
    )
    mut_nt, mut_segments = assemble_transcript(
        model,
        build_transcript_segments(model, intron_start, intron_end, True),
        fetch_sequence,
    )
    cds_start_coordinate, cds_end_coordinate = cds_coordinates(model)
    wt_cds_start0 = transcript_offset_for_coordinate(
        wt_segments, cds_start_coordinate, str(model["strand"])
    )
    mut_cds_start0 = transcript_offset_for_coordinate(
        mut_segments, cds_start_coordinate, str(model["strand"])
    )
    wt_cds_end0 = transcript_offset_for_coordinate(
        wt_segments, cds_end_coordinate, str(model["strand"])
    )
    mut_cds_end0 = transcript_offset_for_coordinate(
        mut_segments, cds_end_coordinate, str(model["strand"])
    )
    if None in {wt_cds_start0, mut_cds_start0, wt_cds_end0, mut_cds_end0}:
        raise ValueError("Annotated CDS bounds do not map to WT and RI transcripts")
    wt_translation = translate_from_annotated_start(wt_nt, int(wt_cds_start0))
    mut_translation = translate_from_annotated_start(mut_nt, int(mut_cds_start0))
    expected = str(reference_protein).strip().rstrip("*")
    if wt_translation["status"] != "translated" or wt_translation["protein"] != expected:
        raise ValueError("WT translation does not match registered GENCODE protein")
    if mut_translation["status"] != "translated":
        raise ValueError("RI transcript disrupts the annotated translation start")
    intron_segment = next(row for row in mut_segments if row["feature"] == "retained_intron")
    intron_start0 = integer(intron_segment["transcript_start0"], "RI transcript start")
    intron_end0 = integer(intron_segment["transcript_end0"], "RI transcript end")
    cds_affected = intron_end0 > int(mut_cds_start0) and intron_start0 <= int(mut_cds_end0)
    frame_status = (
        "not_applicable_non_coding"
        if not cds_affected
        else (
            "in_frame"
            if integer(intron_segment["segment_length_nt"], "RI length") % 3 == 0
            else "frameshift"
        )
    )
    wt_protein = str(wt_translation["protein"])
    mut_protein = str(mut_translation["protein"])
    region = (
        {"start0": 0, "end0": 0, "class": "not_translated_or_no_protein_change"}
        if not cds_affected or wt_protein == mut_protein
        else novel_region(wt_protein, mut_protein, frame_status)
    )
    boundary_coding = [
        boundary - int(mut_cds_start0)
        for boundary in (intron_start0, intron_end0)
        if 0 < boundary - int(mut_cds_start0) < len(str(mut_translation["coding_nt"]))
    ]
    reference_stop_in_mut0 = None
    if wt_translation["stop_codon_start0"] is not None:
        coordinate = genomic_coordinate_for_transcript_offset(
            wt_segments, int(wt_translation["stop_codon_start0"]), str(model["strand"])
        )
        if coordinate is not None:
            reference_stop_in_mut0 = transcript_offset_for_coordinate(
                mut_segments, coordinate, str(model["strand"])
            )
    is_ptc = bool(
        mut_translation["stop_codon_start0"] is not None
        and wt_protein != mut_protein
        and (
            (
                reference_stop_in_mut0 is not None
                and int(mut_translation["stop_codon_start0"]) < int(reference_stop_in_mut0)
            )
            or (
                reference_stop_in_mut0 is None
                and int(mut_translation["stop_codon_start0"]) < int(mut_cds_end0)
            )
        )
    )
    junctions = mutant_exon_junction_offsets(mut_segments, str(model["strand"]))
    nmd_status, last_junction0 = nmd_prediction(
        int(mut_translation["stop_codon_end0"]) if is_ptc else None,
        int(mut_translation["stop_codon_start0"]) if is_ptc else None,
        junctions,
    )
    context = {
        "event_id": event["event_id"],
        "gene_symbol": event["gene_symbol"],
        "transcript_id": model["transcript_id"],
        "chromosome": model["chromosome"],
        "strand": model["strand"],
        "intron_start_1based": intron_start,
        "intron_end_1based": intron_end,
        "wt_transcript_nt": wt_nt,
        "mut_transcript_nt": mut_nt,
        "wt_cds_start0": wt_cds_start0,
        "mut_cds_start0": mut_cds_start0,
        "wt_coding_nt": wt_translation["coding_nt"],
        "mut_coding_nt": mut_translation["coding_nt"],
        "wt_protein": wt_protein,
        "mut_protein": mut_protein,
        "wt_translation_status": "wt_translation_match",
        "event_region_status": ("cds_affected" if cds_affected else "non_coding_intron_retention"),
        "frame_status": frame_status,
        "novel_aa_start_1based": ("" if region["end0"] == 0 else int(region["start0"]) + 1),
        "novel_aa_end_1based": "" if region["end0"] == 0 else int(region["end0"]),
        "novel_region_class": region["class"],
        "ri_boundary_coding_offsets0": ",".join(map(str, boundary_coding)),
        "orf_status": mut_translation["termination_status"],
        "nmd_status": nmd_status,
        "last_mutant_exon_junction0": last_junction0,
        "translation_evidence_tier": (
            "low"
            if nmd_status == "NMD_trigger" or mut_translation["termination_status"] == "nonstop_orf"
            else "primary"
        ),
    }
    provenance = []
    for role, rows in (("WT_reference", wt_segments), ("MUT_candidate", mut_segments)):
        for row in rows:
            provenance.append({"sequence_role": role, **row})
    return context, provenance


def load_reference_proteins(path: Path, selected_transcripts: set[str]):
    proteins = {}
    versionless = {value.split(".", 1)[0] for value in selected_transcripts}
    for record in SeqIO.parse(str(path), "fasta"):
        match = TRANSCRIPT_PATTERN.search(record.description)
        if not match:
            continue
        transcript_id = match.group(0)
        if (
            transcript_id not in selected_transcripts
            and transcript_id.split(".", 1)[0] not in versionless
        ):
            continue
        sequence = str(record.seq).rstrip("*")
        proteins[transcript_id] = sequence
        proteins.setdefault(transcript_id.split(".", 1)[0], sequence)
    return proteins


def _frequency_fields(event: Mapping[str, object]) -> dict[str, object]:
    frequency = floating(event["frequency"], "event frequency")
    return {
        "carrier_patients": integer(event["n_positive"], "n_positive"),
        "eligible_paired_patients": integer(event["n_evaluable"], "n_evaluable"),
        "positive_sample_rate": frequency,
        "positive_sample_percent": frequency * 100.0,
        "hard_normal_tissue_exclusion": False,
        "target_organ_background_flag": False,
        "immune_privileged_expression_flag": False,
        "any_parent_tissue_not_evaluable": True,
    }


def _segment_trace(rows: Sequence[Mapping[str, object]]) -> str:
    payload = [
        {
            "feature": row["feature"],
            "start_1based": integer(row["start"], "segment start"),
            "end_1based": integer(row["end"], "segment end"),
            "transcript_start0": integer(row["transcript_start0"], "transcript start"),
            "transcript_end0": integer(row["transcript_end0"], "transcript end"),
        }
        for row in rows
    ]
    return json.dumps(payload, separators=(",", ":"), sort_keys=True)


def build_s1_tables(membership_rows: Sequence[Mapping[str, object]]):
    import pysam

    retained = [row for row in membership_rows if truthy(row["retained_for_ri_s1"])]
    gene_ids = {str(row["gene_id"]) for row in retained}
    models = load_transcript_models(GTF_PATH, gene_ids)
    master_rows: list[dict[str, object]] = []
    projection_rows: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []
    segment_rows: list[dict[str, object]] = []

    fasta = pysam.FastaFile(str(GENOME_FASTA_PATH))
    try:
        for event in sorted(retained, key=lambda row: str(row["event_id"])):
            lineage_id = stable_id("RILIN", event["event_id"])
            neo_sj_id = stable_id("RIJ", event["event_id"])
            compatible = compatible_models(event, models)
            if not compatible:
                audit_rows.append(
                    {
                        "source_id": contracts.SOURCE_ID,
                        "event_id": event["event_id"],
                        "transcript_id_source": "GENCODE_v49",
                        "transcript_id": "",
                        "transcript_selection": TRANSCRIPT_SELECTION,
                        "neo_sj_id": neo_sj_id,
                        "neo_sj_gene_lineage_id": lineage_id,
                        "reconstruction_id": "",
                        "failed_step": "RI_transcript_projection",
                        "qc_reason": "no_exact_two_boundary_adjacent_protein_coding_transcript",
                        "exclusion_detail": "both intron-side exon boundaries must match one adjacent exon pair",
                        "source_record_count": event["n_studies_observed"],
                    }
                )
                continue
            for model in compatible:
                transcript_id = str(model["transcript_id"])
                reconstruction_id = stable_id("RIREC", event["event_id"], transcript_id)
                wt_input = build_transcript_segments(
                    model,
                    integer(event["intron_start_1based"], "intron start"),
                    integer(event["intron_end_1based"], "intron end"),
                    False,
                )
                mut_input = build_transcript_segments(
                    model,
                    integer(event["intron_start_1based"], "intron start"),
                    integer(event["intron_end_1based"], "intron end"),
                    True,
                )
                wt_nt, wt_segments = assemble_transcript(model, wt_input, fasta.fetch)
                mut_nt, mut_segments = assemble_transcript(model, mut_input, fasta.fetch)
                retained_segment = next(
                    row for row in mut_segments if row["feature"] == "retained_intron"
                )
                projection_context = json.dumps(
                    {
                        "ri_entry_transcript_offset0": integer(
                            retained_segment["transcript_start0"], "RI entry"
                        ),
                        "ri_exit_transcript_offset0": integer(
                            retained_segment["transcript_end0"], "RI exit"
                        ),
                        "model": "full_intron_insertion",
                    },
                    separators=(",", ":"),
                    sort_keys=True,
                )
                frequency = _frequency_fields(event)
                shared = {
                    "source_id": contracts.SOURCE_ID,
                    "event_id": event["event_id"],
                    "gene_symbol": event["gene_symbol"],
                    "transcript_id": transcript_id,
                    "neo_sj_id": neo_sj_id,
                    "neo_sj_gene_lineage_id": lineage_id,
                    "reconstruction_id": reconstruction_id,
                    "canonical_gene_id": event["gene_id"],
                    "canonical_gene_name": event["gene_symbol"],
                    "chromosome": event["chromosome"],
                    "intron_start_1based": event["intron_start_1based"],
                    "intron_end_1based": event["intron_end_1based"],
                    "strand": event["strand"],
                    "kwok_topology": "retained_intron",
                    **frequency,
                }
                master_rows.append(
                    {
                        **shared,
                        "transcript_selection": TRANSCRIPT_SELECTION,
                        "topology_note": "exact_adjacent_exons_with_complete_intron_retention",
                        "n_skipped_exons": 0,
                        "academic_event_label": (
                            f"{event['gene_symbol']} {event['chromosome']}:"
                            f"{event['intron_start_1based']}-{event['intron_end_1based']}"
                            f"({event['strand']}) RI"
                        ),
                        "source_record_count": event["n_studies_observed"],
                    }
                )
                projection_rows.append(
                    {
                        **shared,
                        "projection_status": "pass",
                        "projection_model": PROJECTION_MODEL,
                        "projection_context": projection_context,
                        "junction_evidence": "paired_rmats_RI_two_boundaries_and_intron_body",
                        "reference_model_evidence": "GENCODE_v49_exact_adjacent_exon_pair",
                        "projection_assumption": PROJECTION_ASSUMPTION,
                        "full_length_observed": False,
                        "projection_evidence_tier": PROJECTION_EVIDENCE_TIER,
                        "wt_transcript_nt": wt_nt,
                        "mut_transcript_nt": mut_nt,
                        "mut_junction_offset0": retained_segment["transcript_start0"],
                        "wt_segment_trace": _segment_trace(wt_segments),
                        "mut_segment_trace": _segment_trace(mut_segments),
                    }
                )
                for role, rows in (
                    ("WT_reference", wt_segments),
                    ("MUT_candidate", mut_segments),
                ):
                    for segment in rows:
                        segment_rows.append(
                            {
                                "source_id": contracts.SOURCE_ID,
                                "event_id": event["event_id"],
                                "neo_sj_id": neo_sj_id,
                                "neo_sj_gene_lineage_id": lineage_id,
                                "segment_provenance_id": stable_id(
                                    "RISEG",
                                    reconstruction_id,
                                    role,
                                    segment["segment_index_1based"],
                                ),
                                "reconstruction_id": reconstruction_id,
                                "transcript_id": transcript_id,
                                "sequence_role": role,
                                "segment_index_1based": segment["segment_index_1based"],
                                "segment_feature": segment["feature"],
                                "source_feature_type": segment["feature"],
                                "source_feature_id": segment.get("feature_number", ""),
                                "genomic_start_1based": segment["start"],
                                "genomic_end_1based": segment["end"],
                                "strand": event["strand"],
                                "transcript_start0": segment["transcript_start0"],
                                "transcript_end0": segment["transcript_end0"],
                                "segment_length_nt": segment["segment_length_nt"],
                                "junction_role": (
                                    "retained_intron_segment"
                                    if segment["feature"] == "retained_intron"
                                    else "reference_exon"
                                ),
                                "coordinate_convention": "genome_1based_closed;transcript_0based_half_open",
                                "segment_nt_sha256": HASH_NOT_COMPUTED,
                            }
                        )
    finally:
        fasta.close()

    validate_unique(master_rows, ("reconstruction_id",), "S1 master")
    validate_unique(projection_rows, ("reconstruction_id",), "S1 projection")
    validate_unique(
        segment_rows,
        ("segment_provenance_id",),
        "S1 segment provenance",
    )
    qc_rows = [
        qc_row(
            "S1",
            "retained_event_partition",
            len({row["event_id"] for row in master_rows})
            + len({row["event_id"] for row in audit_rows})
            == len(retained),
            len(retained),
            "each retained RI event has an exact transcript or explicit exclusion",
        ),
        qc_row(
            "S1",
            "exact_two_boundary_projection",
            all(row["transcript_selection"] == TRANSCRIPT_SELECTION for row in master_rows),
            len(master_rows),
            "all projections use exact adjacent GENCODE v49 exon boundaries",
        ),
    ]
    return {
        "master": master_rows,
        "projection": projection_rows,
        "audit": audit_rows,
        "segments": segment_rows,
        "qc": qc_rows,
    }


def _surveillance(context: Mapping[str, object]) -> str:
    if context["nmd_status"] == "NMD_trigger":
        return "nmd_risk"
    if context["orf_status"] == "nonstop_orf":
        return "nonstop_decay_risk"
    return "no_blocking_nmd_prediction"


def build_s2_tables(projection_rows: Sequence[Mapping[str, object]]):
    import pysam

    gene_ids = {str(row["canonical_gene_id"]) for row in projection_rows}
    models = load_transcript_models(GTF_PATH, gene_ids)
    selected_transcripts = {str(row["transcript_id"]) for row in projection_rows}
    proteins = load_reference_proteins(PROTEIN_FASTA_PATH, selected_transcripts)
    contexts: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    segment_rows: list[dict[str, object]] = []
    fasta = pysam.FastaFile(str(GENOME_FASTA_PATH))
    try:
        for projection in projection_rows:
            transcript_id = str(projection["transcript_id"])
            model = models.get(transcript_id)
            reconstruction_id = str(projection["reconstruction_id"])
            if model is None:
                exclusions.append(
                    {
                        "source_id": contracts.SOURCE_ID,
                        "event_id": projection["event_id"],
                        "transcript_id": transcript_id,
                        "reconstruction_id": reconstruction_id,
                        "neo_sj_gene_lineage_id": projection["neo_sj_gene_lineage_id"],
                        "projection_model": projection["projection_model"],
                        "failed_step": "RI_sequence_context",
                        "qc_reason": "registered_transcript_model_missing",
                        "exclusion_detail": "GENCODE v49 transcript model unavailable",
                    }
                )
                continue
            protein = proteins.get(transcript_id) or proteins.get(transcript_id.split(".", 1)[0])
            if protein is None:
                exclusions.append(
                    {
                        "source_id": contracts.SOURCE_ID,
                        "event_id": projection["event_id"],
                        "transcript_id": transcript_id,
                        "reconstruction_id": reconstruction_id,
                        "neo_sj_gene_lineage_id": projection["neo_sj_gene_lineage_id"],
                        "projection_model": projection["projection_model"],
                        "failed_step": "RI_reference_translation",
                        "qc_reason": "registered_gencode_protein_missing",
                        "exclusion_detail": "GENCODE v49 protein FASTA has no transcript",
                    }
                )
                continue
            event = {
                "event_id": projection["event_id"],
                "gene_id": projection["canonical_gene_id"],
                "gene_symbol": projection["gene_symbol"],
                "chromosome": projection["chromosome"],
                "strand": projection["strand"],
                "intron_start_1based": projection["intron_start_1based"],
                "intron_end_1based": projection["intron_end_1based"],
            }
            try:
                built, provenance = build_ri_context(event, model, protein, fasta.fetch)
            except ValueError as error:
                exclusions.append(
                    {
                        "source_id": contracts.SOURCE_ID,
                        "event_id": projection["event_id"],
                        "transcript_id": transcript_id,
                        "reconstruction_id": reconstruction_id,
                        "neo_sj_gene_lineage_id": projection["neo_sj_gene_lineage_id"],
                        "projection_model": projection["projection_model"],
                        "failed_step": "RI_sequence_context",
                        "qc_reason": str(error),
                        "exclusion_detail": "protected RI ORF/context construction failed",
                    }
                )
                continue
            mut_segments = [row for row in provenance if row["sequence_role"] == "MUT_candidate"]
            retained_segment = next(
                row for row in mut_segments if row["feature"] == "retained_intron"
            )
            projection_context = json.loads(str(projection["projection_context"]))
            projection_context["ri_boundary_coding_offsets0"] = [
                integer(value, "RI coding boundary")
                for value in str(built["ri_boundary_coding_offsets0"]).split(",")
                if value != ""
            ]
            context_row = {
                "source_id": contracts.SOURCE_ID,
                "event_id": built["event_id"],
                "gene_symbol": built["gene_symbol"],
                "transcript_id": built["transcript_id"],
                "reconstruction_id": reconstruction_id,
                "neo_sj_id": projection["neo_sj_id"],
                "neo_sj_gene_lineage_id": projection["neo_sj_gene_lineage_id"],
                "canonical_gene_id": projection["canonical_gene_id"],
                "canonical_gene_name": projection["canonical_gene_name"],
                "chromosome": built["chromosome"],
                "intron_start_1based": built["intron_start_1based"],
                "intron_end_1based": built["intron_end_1based"],
                "strand": built["strand"],
                "kwok_topology": "retained_intron",
                "projection_model": projection["projection_model"],
                "projection_context": json.dumps(
                    projection_context, separators=(",", ":"), sort_keys=True
                ),
                "junction_evidence": projection["junction_evidence"],
                "reference_model_evidence": projection["reference_model_evidence"],
                "projection_assumption": projection["projection_assumption"],
                "full_length_observed": False,
                "projection_evidence_tier": projection["projection_evidence_tier"],
                "event_region_status": built["event_region_status"],
                "frame_status": built["frame_status"],
                "novel_aa_start_1based": built["novel_aa_start_1based"],
                "novel_aa_end_1based": built["novel_aa_end_1based"],
                "novel_region_class": built["novel_region_class"],
                "orf_status": built["orf_status"],
                "nmd_status": built["nmd_status"],
                "rna_surveillance_prediction": _surveillance(built),
                "translation_evidence_tier": built["translation_evidence_tier"],
                "mut_junction_offset0": retained_segment["transcript_start0"],
                "mut_cds_start0": built["mut_cds_start0"],
                "wt_cds_start0": built["wt_cds_start0"],
                "wt_cds_end0": integer(built["wt_cds_start0"], "WT CDS start")
                + len(str(built["wt_coding_nt"])),
                "first_cds_phase": model["first_cds_phase"],
                "wt_translation_status": built["wt_translation_status"],
                "wt_segment_trace": projection["wt_segment_trace"],
                "mut_segment_trace": projection["mut_segment_trace"],
                "carrier_patients": projection["carrier_patients"],
                "eligible_paired_patients": projection["eligible_paired_patients"],
                "positive_sample_rate": projection["positive_sample_rate"],
                "positive_sample_percent": projection["positive_sample_percent"],
                "hard_normal_tissue_exclusion": projection["hard_normal_tissue_exclusion"],
                "target_organ_background_flag": projection["target_organ_background_flag"],
                "immune_privileged_expression_flag": projection[
                    "immune_privileged_expression_flag"
                ],
                "any_parent_tissue_not_evaluable": projection["any_parent_tissue_not_evaluable"],
                "context_type": "splicing_retained_intron",
                "reading_frame": built["frame_status"],
                "orf_start_aa_1based": 1 if built["mut_protein"] else "",
                "orf_end_aa_1based": len(str(built["mut_protein"])),
                "target_position_aa_1based": (
                    ""
                    if not str(built["novel_aa_start_1based"])
                    else f"{built['novel_aa_start_1based']}-{built['novel_aa_end_1based']}"
                ),
                "reference_sequence": built["wt_protein"],
                "altered_sequence": built["mut_protein"],
                "reference_coding_sequence": built["wt_coding_nt"],
                "altered_coding_sequence": built["mut_coding_nt"],
                "wt_transcript_nt": built["wt_transcript_nt"],
                "mut_transcript_nt": built["mut_transcript_nt"],
                "context_qc_status": "pass",
                "sequence_sha256": HASH_NOT_COMPUTED,
            }
            contexts.append(context_row)
            for row in provenance:
                segment_rows.append(
                    {
                        "source_id": contracts.SOURCE_ID,
                        "event_id": built["event_id"],
                        "reconstruction_id": reconstruction_id,
                        "transcript_id": built["transcript_id"],
                        "sequence_role": row["sequence_role"],
                        "segment_index_1based": row["segment_index_1based"],
                        "segment_feature": row["feature"],
                        "genomic_start_1based": row["start"],
                        "genomic_end_1based": row["end"],
                        "strand": built["strand"],
                        "transcript_start0": row["transcript_start0"],
                        "transcript_end0": row["transcript_end0"],
                        "segment_length_nt": row["segment_length_nt"],
                        "coordinate_convention": "genome_1based_closed;transcript_0based_half_open",
                    }
                )
    finally:
        fasta.close()

    validate_unique(contexts, ("reconstruction_id",), "S2 context")
    qc_rows = [
        qc_row(
            "S2",
            "projection_partition",
            len(contexts) + len(exclusions) == len(projection_rows),
            f"pass={len(contexts)};fail={len(exclusions)}",
            "each S1 reconstruction enters one S2 context or exclusion",
        ),
        qc_row(
            "S2",
            "wt_translation_parity",
            all(row["wt_translation_status"] == "wt_translation_match" for row in contexts),
            len(contexts),
            "all formal RI contexts reproduce the registered GENCODE protein",
        ),
    ]
    return {
        "contexts": contexts,
        "exclusions": exclusions,
        "segments": segment_rows,
        "qc": qc_rows,
    }


def translate_exact(coding_nt: str) -> str:
    sequence = str(coding_nt).upper()
    if not sequence or len(sequence) % 3 or set(sequence).difference("ACGT"):
        raise ValueError("coding NT must contain complete unambiguous codons")
    protein = str(Seq(sequence).translate())
    if set(protein).difference(contracts.STANDARD_AMINO_ACIDS):
        raise ValueError("coding NT translates to a non-standard amino acid")
    return protein


def build_s3_tables(context_rows: Sequence[Mapping[str, object]]):
    occurrences: list[dict[str, object]] = []
    exclusions: list[dict[str, object]] = []
    for context in context_rows:
        mut_protein = str(context["altered_sequence"])
        wt_protein = str(context["reference_sequence"])
        mut_coding = str(context["altered_coding_sequence"]).upper()
        wt_coding = str(context["reference_coding_sequence"]).upper()
        if translate_exact(mut_coding) != mut_protein:
            raise ValueError("S2 mutant coding NT does not reproduce its protein")
        start_text = str(context["novel_aa_start_1based"]).strip()
        end_text = str(context["novel_aa_end_1based"]).strip()
        projection_context = json.loads(str(context["projection_context"]))
        boundary_offsets = tuple(
            sorted(
                set(
                    integer(value, "RI coding boundary")
                    for value in projection_context.get("ri_boundary_coding_offsets0", [])
                )
            )
        )
        for mhc_class, lengths in (
            ("HLA_I", contracts.HLA_I_LENGTHS),
            ("HLA_II", contracts.HLA_II_LENGTHS),
        ):
            before = len(occurrences)
            if start_text and end_text:
                novel_start0 = integer(start_text, "novel start") - 1
                novel_end0 = integer(end_text, "novel end")
                for length in lengths:
                    for peptide_start0 in range(max(0, len(mut_protein) - length + 1)):
                        peptide_end0 = peptide_start0 + length
                        if not (peptide_start0 < novel_end0 and peptide_end0 > novel_start0):
                            continue
                        peptide = mut_protein[peptide_start0:peptide_end0]
                        peptide_nt = mut_coding[peptide_start0 * 3 : peptide_end0 * 3]
                        if translate_exact(peptide_nt) != peptide:
                            raise ValueError("RI peptide AA/NT reverse validation failed")
                        if peptide in wt_protein:
                            continue
                        crossed = tuple(
                            offset
                            for offset in boundary_offsets
                            if peptide_start0 * 3 < offset < peptide_end0 * 3
                        )
                        if crossed:
                            overlap_class = (
                                "within_codon_junction"
                                if any(offset % 3 for offset in crossed)
                                else "between_codon_junction"
                            )
                            peptide_origin = "junction_spanning"
                            wt_peptide = contracts.CONTROLLED_NA
                            wt_nt = contracts.CONTROLLED_NA
                            wt_policy = "not_applicable_no_contiguous_wt_RI_boundary"
                        elif str(context["reading_frame"]) == "frameshift":
                            overlap_class = "frameshift_neoorf_distal"
                            peptide_origin = "frameshift_neoORF"
                            wt_peptide = contracts.CONTROLLED_NA
                            wt_nt = contracts.CONTROLLED_NA
                            wt_policy = "not_applicable_frameshift_neoORF"
                        else:
                            overlap_class = "in_frame_novel_aa_distal"
                            peptide_origin = "in_frame_novel_aa"
                            if peptide_end0 <= len(wt_protein):
                                wt_peptide = wt_protein[peptide_start0:peptide_end0]
                                wt_nt = wt_coding[peptide_start0 * 3 : peptide_end0 * 3]
                                if translate_exact(wt_nt) != wt_peptide:
                                    raise ValueError("RI same-position WT AA/NT validation failed")
                                wt_policy = "same_position_in_frame_novel_region_wt_peptide"
                            else:
                                wt_peptide = contracts.CONTROLLED_NA
                                wt_nt = contracts.CONTROLLED_NA
                                wt_policy = "not_applicable_wt_sequence_out_of_range"
                        occurrences.append(
                            {
                                **{
                                    field: context[field]
                                    for field in contracts.S3_OCCURRENCE_COLUMNS
                                    if field in context
                                },
                                "peptide_id": stable_id(
                                    "RIPEP",
                                    contracts.SOURCE_ID,
                                    peptide,
                                    length,
                                ),
                                "mhc_class": mhc_class,
                                "peptide_sequence": peptide,
                                "peptide_length": length,
                                "peptide_start_aa_1based": peptide_start0 + 1,
                                "peptide_end_aa_1based": peptide_end0,
                                "contains_target_site": True,
                                "junction_overlap_class": overlap_class,
                                "peptide_origin": peptide_origin,
                                "mutant_peptide_coding_nt": peptide_nt,
                                "wt_control_peptide": wt_peptide,
                                "wt_control_coding_nt": wt_nt,
                                "wt_control_policy": wt_policy,
                            }
                        )
            if len(occurrences) == before:
                exclusions.append(
                    {
                        "source_id": contracts.SOURCE_ID,
                        "event_id": context["event_id"],
                        "transcript_id": context["transcript_id"],
                        "reconstruction_id": context["reconstruction_id"],
                        "neo_sj_gene_lineage_id": context["neo_sj_gene_lineage_id"],
                        "mhc_class": mhc_class,
                        "failed_step": "RI_peptide_generation",
                        "qc_reason": "no_nonself_peptide_overlaps_translated_RI_region",
                    }
                )

    validate_unique(
        occurrences,
        (
            "source_id",
            "event_id",
            "reconstruction_id",
            "mhc_class",
            "peptide_sequence",
            "peptide_start_aa_1based",
            "peptide_end_aa_1based",
        ),
        "S3 occurrence",
    )
    peptide_groups: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in occurrences:
        peptide_groups[str(row["peptide_id"])].append(row)
    master_rows = [
        {
            "source_id": contracts.SOURCE_ID,
            "peptide_id": peptide_id,
            "peptide_sequence": rows[0]["peptide_sequence"],
            "peptide_length": rows[0]["peptide_length"],
            "source_event_count": len({str(row["event_id"]) for row in rows}),
            "source_context_count": len({str(row["reconstruction_id"]) for row in rows}),
        }
        for peptide_id, rows in sorted(peptide_groups.items())
    ]
    qc_rows = [
        qc_row(
            "S3",
            "occurrence_keys_unique",
            True,
            len(occurrences),
            "event, reconstruction, MHC class, peptide and position are unique",
        ),
        qc_row(
            "S3",
            "peptide_master_occurrence_closure",
            set(peptide_groups) == {str(row["peptide_id"]) for row in master_rows},
            len(master_rows),
            "every occurrence peptide has one stable master row",
        ),
        qc_row(
            "S3",
            "hla_i_length_contract",
            all(
                row["mhc_class"] != "HLA_I"
                or integer(row["peptide_length"], "peptide length") in contracts.HLA_I_LENGTHS
                for row in occurrences
            ),
            sum(row["mhc_class"] == "HLA_I" for row in occurrences),
            "formal HLA-I occurrences are 8-11 aa",
        ),
    ]
    return {
        "master": master_rows,
        "occurrences": occurrences,
        "exclusions": exclusions,
        "qc": qc_rows,
    }
