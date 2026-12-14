# Biological logic | SNVs and indels | S0 Event frequency
# Select dual-resource hotspot groups, trace their protein changes to MAF and COSMIC records, and
# reconcile carrier counts against the two resource tables.
# Reuse a reviewed transcript assignment only for a matching variant, gene, protein
# change and transcript.
# Emit separate variant, mapping and event tables.

"""S0. Link dual-resource hotspot groups to source records and the chosen GENCODE transcripts."""

from datetime import datetime, timezone
from pathlib import Path
import importlib
import importlib.util
import json
import os
import sys
import time

import pandas as pd

# Parameters
SCRIPT_ROOT = Path(__file__).resolve().parent
CORE = SCRIPT_ROOT.parent
PROJECT_ROOT = CORE.parents[2]
BRANCH = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL"
V104 = BRANCH / "05_cosmic_v104"
EXPANDED = BRANCH / "08_cbioportal_expansion"
OUTPUT = BRANCH / "02_output/00_event_frequency"
FREQUENCY_INPUTS = OUTPUT / "frequency_inputs"
GROUP_FILE = FREQUENCY_INPUTS / "hotspot_groups.tsv"
ALIAS_FILE = FREQUENCY_INPUTS / "group_annotation_map.tsv"
TARGET_FILE = FREQUENCY_INPUTS / "protein_annotation_frequencies.tsv"
CBIO_MUTATION_FILE = EXPANDED / "01_input/02_mutation_records.tsv.gz"
# Preserve reviewed transcript choices for exact variant, gene and protein matches.
TRANSCRIPT_MAP = V104 / "04_sequence_pipeline/00_event_frequency/02_variant_protein_event_map.tsv"
MAF_CHUNK_ROWS = 100000
HGNC = PROJECT_ROOT / "data/raw/02_cBioPortal/01_input/reference_data/hgnc_complete_set.txt"
REFERENCE_ROOT = Path(
    os.environ.get("SNV_INDEL_GRCH38_REFERENCE_DIR", "/opt/gcneo/data/refdata/gencode_ref_v49")
)
GTF_FILES = {
    "GRCh38": REFERENCE_ROOT / "gencode.v49.primary_assembly.annotation.gtf",
    "GRCh37": Path(
        os.environ.get("SNV_INDEL_GRCH37_REFERENCE_DIR", REFERENCE_ROOT / "GRCh37_mapping")
    )
    / "gencode.v49lift37.annotation.gtf",
}
MEMORY_LIMIT_GIB = 12
sys.path.insert(0, str(SCRIPT_ROOT))
INPUT = importlib.import_module("01_input_data")
BIO = importlib.import_module("02_biological_keys")
S0 = importlib.import_module("03_event_frequency_analysis")
MIN_FREQUENCY = INPUT.MIN_FREQUENCY


def read_table(path):
    if path.suffix == ".gz":
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    with path.open(encoding="utf-8") as handle:
        first = next(
            i for i, line in enumerate(handle) if line.strip() and not line.startswith("#")
        )
    return pd.read_csv(path, sep="\t", skiprows=first, dtype=str, keep_default_na=False)


def main():
    import resource

    started = time.monotonic()
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT_GIB * 1024**3,) * 2)
    OUTPUT.mkdir(parents=True, exist_ok=True)
    spec = importlib.util.spec_from_file_location(
        "cross_resource_s1_input", CORE / "s1_event_transcript/01_input_data.py"
    )
    S1 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(S1)

    INPUT.prepare_inputs(EXPANDED / "02_output", FREQUENCY_INPUTS)
    # Selection is at the hotspot-group level; transcript-related protein labels
    # remain distinct sequence events and map back to one biological hotspot group.
    groups = read_table(GROUP_FILE)
    selected_groups = groups.loc[
        groups.both_detected.eq("True") & groups.either_ge1pct.eq("True")
    ].copy()
    assert selected_groups.identity_group_id.is_unique
    aliases = read_table(ALIAS_FILE)
    aliases = aliases.loc[aliases.identity_group_id.isin(selected_groups.identity_group_id)].copy()
    targets = read_table(TARGET_FILE)
    targets = targets.loc[targets.event_id.isin(aliases.event_id)].copy()
    assert targets.event_id.is_unique and set(targets.event_id) == set(aliases.event_id)
    targets.to_csv(OUTPUT / "13_target_frequency_snapshot.tsv", sep="\t", index=False)
    groups.to_csv(OUTPUT / "15_all_hotspot_groups.tsv", sep="\t", index=False)
    selected_groups.to_csv(OUTPUT / "16_selected_hotspot_groups.tsv", sep="\t", index=False)
    aliases.to_csv(OUTPUT / "17_group_protein_annotation_map.tsv", sep="\t", index=False)

    hgnc = read_table(HGNC)
    hgnc = hgnc.loc[hgnc.status.eq("Approved")].set_index("symbol")
    old_map = read_table(TRANSCRIPT_MAP)
    old_map["gene_base"] = old_map.gene_id.str.split(".").str[0]
    old_map["source_enst_base"] = old_map.transcript_id_source.str.split(".").str[0]

    # Extract primary non-TCGA cBioPortal observations and verify the raw MAF keys.
    cbio = read_table(CBIO_MUTATION_FILE)
    cbio = cbio.loc[
        cbio.retained_primary.eq("true")
        & cbio.study_id.ne("stad_tcga")
        & cbio.event_id.isin(targets.event_id)
    ].copy()
    source_records = []
    raw_files = []
    for filename, subset in cbio.groupby("source_file", sort=True):
        # Large pan-cancer MAFs are streamed; original zero-based data-row indices remain intact.
        source = PROJECT_ROOT / filename
        with source.open(encoding="utf-8") as handle:
            header = next(
                i for i, line in enumerate(handle) if line.strip() and not line.startswith("#")
            )
        requested = set(subset.source_record_number.astype(int) - 1)
        parts = []
        for chunk in pd.read_csv(
            source,
            sep="\t",
            skiprows=header,
            dtype=str,
            keep_default_na=False,
            chunksize=MAF_CHUNK_ROWS,
        ):
            parts.append(chunk.loc[chunk.index.isin(requested)])
        raw = pd.concat(parts).apply(lambda col: col.str.strip())
        assert set(raw.index) == requested
        raw = raw.replace({"NA": "", "N/A": "", "None": "", "Not Available": ""})
        raw_files.append(filename)
        for record in subset.to_dict("records"):
            observed = raw.loc[int(record["source_record_number"]) - 1].to_dict()
            assert observed["Tumor_Sample_Barcode"] == record["sample_id"]
            assert observed["Hugo_Symbol"] == record["raw_gene_symbol"]
            assert observed.get("Transcript_ID", "") == record["raw_transcript_id"]
            build, chrom, start, end, ref, alt = record["genomic_event_id"].split(":")
            assert build == "GRCh37"
            for field, value in [
                ("Chromosome", chrom),
                ("Start_Position", start),
                ("End_Position", end),
                ("Reference_Allele", ref),
                ("Tumor_Seq_Allele2", alt),
            ]:
                assert observed[field] == value
            observed.update(
                study_id=record["study_id"],
                global_patient_id=record["global_patient_id"],
                global_sample_id=record["study_id"] + ":" + record["sample_id"],
                event_id=record["genomic_event_id"],
                protein_change=record["protein_change"],
                analysis_included="TRUE",
            )
            row = S0.adapt_record(
                {
                    "source_database": "cBioPortal",
                    "genome_build": build,
                    "cohort_id": "cBioPortal_non_TCGA_discovery",
                },
                observed,
            )
            row["source_record_locator"] += "|sample:" + record["sample_id"]
            row.update(
                target_event_id=record["event_id"],
                study_id=record["study_id"],
                source_file=filename,
                source_record_number=record["source_record_number"],
            )
            source_records.append(row)

    # v104 source records carry clinical Individual IDs from the Sample registry.
    cosmic = read_table(V104 / "01_input/05_included_somatic_records.tsv.gz")
    cosmic = cosmic.loc[cosmic.event_id.isin(targets.event_id)]
    for observed in cosmic.to_dict("records"):
        observed["MUTATION_AA"] = observed["protein_change"]
        observed["analysis_included"] = "TRUE"
        row = S0.adapt_record(
            {
                "source_database": "COSMIC",
                "genome_build": "GRCh38",
                "cohort_id": "COSMIC_v104_GC_GEJC",
            },
            observed,
        )
        row.update(
            patient_id=observed["patient_id"],
            carrier_counting_id=observed["patient_id"],
            target_event_id=observed["event_id"],
            study_id=observed["COSMIC_STUDY_ID"],
            source_file=str(
                (V104 / "01_input/05_included_somatic_records.tsv.gz").relative_to(PROJECT_ROOT)
            ),
            source_record_number=observed["source_record_number"],
        )
        source_records.append(row)
    del cosmic
    records = pd.DataFrame(source_records)
    records["raw_protein_change"] = records.protein_change
    records["raw_transcript_id"] = records.transcript_id_source
    records["raw_hgvsc"] = records.hgvsc
    records["raw_hgvsp"] = records.hgvsp
    records["raw_gene_symbol"] = records.source_gene_symbol
    assert set(records.target_event_id) == set(targets.event_id)

    # Independently preserve both recurrence numerators before transcript selection.
    parity = []
    for database, suffix in [("COSMIC", "cosmic"), ("cBioPortal", "cbioportal")]:
        observed = (
            records.loc[records.source_database.eq(database)]
            .groupby("target_event_id")
            .carrier_counting_id.nunique()
        )
        for target in targets.to_dict("records"):
            expected = int(float(target["n_positive_discovery_" + suffix]))
            actual = int(observed.get(target["event_id"], 0))
            assert actual == expected, (database, target["event_id"], actual, expected)
            parity.append(
                {
                    "source_database": database,
                    "target_event_id": target["event_id"],
                    "frequency_n_positive": expected,
                    "source_n_positive": actual,
                    "status": "pass",
                }
            )
    pd.DataFrame(parity).to_csv(OUTPUT / "14_source_frequency_parity.tsv", sep="\t", index=False)
    print("Source carrier parity passed; loading matched GENCODE registries", flush=True)
    registries = {build: BIO.load_transcript_registry(path) for build, path in GTF_FILES.items()}
    indices = {build: BIO.gene_index(registry) for build, registry in registries.items()}

    # Reuse validated exact mappings; new source transcripts use the same existing
    # source-ENST -> MANE -> deterministic fallback policy and explicit HGNC gene QC.
    selection_keys = [
        "target_event_id",
        "variant_id",
        "genome_build",
        "transcript_id_source",
        "hgvsc",
        "hgvsp",
    ]
    selection = []
    for observed in records.drop_duplicates(selection_keys).to_dict("records"):
        target = targets.loc[targets.event_id.eq(observed["target_event_id"])].iloc[0]
        gene_id = hgnc.loc[target.gene_symbol, "ensembl_gene_id"]
        assert gene_id.startswith("ENSG")
        source_base = observed["transcript_id_source"].split(".")[0]
        frozen = old_map.loc[
            old_map.variant_id.eq(observed["variant_id"])
            & old_map.gene_base.eq(gene_id)
            & old_map.protein_change.eq(observed["protein_change"])
            & (
                old_map.source_enst_base.eq(source_base)
                | old_map.transcript_id_base.eq(source_base)
            )
        ].drop_duplicates("transcript_id")
        row = {k: observed[k] for k in selection_keys}
        if len(frozen) == 1:
            template = frozen.iloc[0]
            fields = [
                "gene_id",
                "gene_symbol",
                "gene_identity_source",
                "gene_identity_status",
                "event_id",
                "transcript_symbol",
                "transcript_id",
                "transcript_id_base",
                "transcript_selection",
            ]
            row.update({field: template[field] for field in fields})
            row["annotation_reuse_status"] = (
                "same_variant_gene_protein_and_source_ENST_frozen_selection"
            )
            row["selected_hgvsc"] = observed["hgvsc"] or template["hgvsc"]
            row["selected_hgvsp"] = observed["hgvsp"] or template["hgvsp"]
        else:
            assert len(frozen) == 0, (observed["target_event_id"], observed["variant_id"])
            registry = registries[observed["genome_build"]]
            transcript, policy = BIO.select_transcript(
                observed["transcript_id_source"],
                gene_id,
                registry,
                indices[observed["genome_build"]],
            )
            assert transcript.gene_id.split(".")[0] == gene_id
            row.update(
                gene_id=transcript.gene_id,
                gene_symbol=transcript.gene_symbol,
                gene_identity_source="HGNC_and_build_matched_GENCODE",
                gene_identity_status="stable_Ensembl_gene_ID_verified",
                event_id=BIO.format_snv_indel_event_id(
                    transcript.gene_symbol, observed["protein_change"]
                ),
                transcript_symbol=transcript.transcript_symbol,
                transcript_id=transcript.transcript_id,
                transcript_id_base=transcript.transcript_id_base,
                transcript_selection=policy,
                annotation_reuse_status="new_source_record_existing_transcript_selection_policy",
                selected_hgvsc=observed["hgvsc"],
                selected_hgvsp=observed["hgvsp"],
            )
        assert row["selected_hgvsc"] and row["selected_hgvsp"], row
        selection.append(row)
    selection = pd.DataFrame(selection)
    records = records.drop(
        columns=[
            "gene_id",
            "gene_symbol",
            "gene_identity_source",
            "gene_identity_status",
            "event_id",
        ]
    ).merge(selection, on=selection_keys, how="left", validate="many_to_one")
    records["hgvsc"] = records.selected_hgvsc
    records["hgvsp"] = records.selected_hgvsp
    assert records.transcript_id.notna().all()
    records["sequence_event_id"] = records.event_id
    crosswalk = records[
        [
            "target_event_id",
            "sequence_event_id",
            "source_id",
            "gene_symbol",
            "gene_id",
            "protein_change",
        ]
    ].copy()
    crosswalk["gene_id"] = crosswalk.gene_id.str.split(".").str[0]
    crosswalk = crosswalk.drop_duplicates().rename(columns={"gene_symbol": "sequence_gene_symbol"})
    crosswalk = crosswalk.merge(
        targets[["event_id", "gene_symbol"]].rename(
            columns={"event_id": "target_event_id", "gene_symbol": "target_gene_symbol"}
        ),
        on="target_event_id",
        validate="one_to_one",
    )
    assert crosswalk.target_event_id.is_unique and crosswalk.sequence_event_id.is_unique
    crosswalk["mapping_rule"] = "HGNC_stable_gene_and_explicit_source_protein_annotation"

    variant_rows = []
    for _, group in records.groupby(["source_id", "variant_id"], sort=True):
        first = group.iloc[0]
        row = {
            field: str(first[field])
            for field in S1.VARIANT_COLUMNS
            if field
            not in [
                "variant_normalization_status",
                "supporting_source_databases",
                "source_record_count",
            ]
        }
        row.update(
            variant_normalization_status="minimal_trimmed_source_alleles",
            supporting_source_databases=";".join(sorted(set(group.source_database))),
            source_record_count=str(len(group)),
        )
        variant_rows.append(row)
    mapping_rows = []
    for _, group in records.groupby(
        ["source_id", "event_id", "variant_id", "transcript_id"], sort=True
    ):
        # A fallback annotation must never shadow a directly observed source ENST.
        direct = group.transcript_id_source.str.split(".").str[0].eq(group.transcript_id_base)
        candidates = group.loc[direct] if direct.any() else group
        first = candidates.sort_values(
            ["transcript_id_source", "hgvsc", "hgvsp", "source_database"]
        ).iloc[0]
        assert (
            not direct.any() or first.transcript_id_source.split(".")[0] == first.transcript_id_base
        )
        row = {
            field: str(first[field])
            for field in S1.MAP_COLUMNS
            if field not in ["supporting_source_databases", "source_record_count"]
        }
        row.update(
            supporting_source_databases=";".join(sorted(set(group.source_database))),
            source_record_count=str(len(group)),
        )
        mapping_rows.append(row)
    membership = []
    frequency = []
    for target in targets.to_dict("records"):
        group = records.loc[records.target_event_id.eq(target["event_id"])]
        first = group.iloc[0]
        common = {
            field: str(first[field])
            for field in ["source_id", "gene_id", "gene_symbol", "event_id", "protein_change"]
        }
        common.update(
            source_gene_symbols=";".join(sorted(set(group.source_gene_symbol))),
            source_event_ids=";".join(sorted(set(group.source_event_id))),
            gene_identity_statuses=";".join(sorted(set(group.gene_identity_status))),
        )
        qualifying = []
        for database, suffix, cohort in [
            ("COSMIC", "cosmic", "COSMIC_v104_GC_GEJC"),
            ("cBioPortal", "cbioportal", "cBioPortal_non_TCGA_discovery"),
        ]:
            f = float(target["frequency_discovery_" + suffix])
            if f >= MIN_FREQUENCY:
                qualifying.append(cohort)
            frequency.append(
                {
                    **common,
                    "cohort_id": cohort,
                    "n_positive": target["n_positive_discovery_" + suffix],
                    "n_evaluable": target["n_evaluable_discovery_" + suffix],
                    "frequency": str(f),
                    "frequency_level": "protein_event",
                    "counting_unit": "patient",
                    "deduplication_key": "carrier_counting_id",
                    "denominator_definition": "v104_clinical_WES_WGS_patient_registry"
                    if database == "COSMIC"
                    else "non_TCGA_gene_assay_patient_union",
                }
            )
        membership.append(
            {
                **common,
                "shared_public_threshold": str(MIN_FREQUENCY),
                "max_protein_event_frequency": str(
                    max(
                        float(target["frequency_discovery_cosmic"]),
                        float(target["frequency_discovery_cbioportal"]),
                    )
                ),
                "qualifying_cohort_ids": ";".join(sorted(qualifying)),
                "shared_public_status": "shared_public",
                "peptide_eligibility_status": "included",
                "peptide_eligibility_reason": "protein_annotation_of_both_resource_detected_hotspot_group_with_either_frequency_ge1pct",
            }
        )
    S1.validate_source_tables(variant_rows, mapping_rows, membership)
    for name, rows, columns in [
        ("01_variant_master.tsv", variant_rows, S1.VARIANT_COLUMNS),
        ("02_variant_protein_event_map.tsv", mapping_rows, S1.MAP_COLUMNS),
        ("03_event_frequency_master.tsv", frequency, S0.EVENT_FREQUENCY_COLUMNS),
        ("04_event_membership.tsv", membership, S1.MEMBERSHIP_COLUMNS),
    ]:
        pd.DataFrame(rows, columns=columns).to_csv(OUTPUT / name, sep="\t", index=False)
    for name, columns in [
        ("07_variant_carrier_map.tsv", S0.CARRIER_COLUMNS),
        ("10_source_variant_protein_event_map.tsv", S0.SOURCE_MAP_COLUMNS),
    ]:
        frame = records.copy()
        frame["source_record_count"] = "1"
        frame[list(columns)].to_csv(OUTPUT / name, sep="\t", index=False)
    records.to_csv(OUTPUT / "11_source_record_trace.tsv", sep="\t", index=False)
    crosswalk.to_csv(OUTPUT / "12_target_event_crosswalk.tsv", sep="\t", index=False)
    pd.DataFrame(columns=S0.EXCLUSION_COLUMNS).to_csv(
        OUTPUT / "05_exclusion_audit.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        [
            {"check_id": "source_patient_numerators", "status": "pass", "n_checked": len(parity)},
            {
                "check_id": "matched_reference_gene_transcript_schema",
                "status": "pass",
                "n_checked": len(mapping_rows),
            },
        ]
    ).to_csv(OUTPUT / "06_qc.tsv", sep="\t", index=False)
    S1.validate_source_tables(
        S1.read_tsv(OUTPUT / "01_variant_master.tsv", S1.VARIANT_COLUMNS),
        S1.read_tsv(OUTPUT / "02_variant_protein_event_map.tsv", S1.MAP_COLUMNS),
        S1.read_tsv(OUTPUT / "04_event_membership.tsv", S1.MEMBERSHIP_COLUMNS),
    )
    metadata = {
        "stage_id": "S0",
        "status": "complete",
        "blocking_qc_status": "pass",
        "run_id": datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        + "_cross_resource_mutation",
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "n_display_groups": len(groups),
        "n_selected_groups": len(selected_groups),
        "n_core_groups": int(selected_groups.both_ge1pct.eq("True").sum()),
        "n_protein_annotations": len(targets),
        "n_variant_transcript_relations": len(mapping_rows),
        "n_variants": len(variant_rows),
        "n_source_records": len(records),
        "elapsed_seconds": round(time.monotonic() - started, 2),
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "raw_MAF_inputs": raw_files,
        "reference_GTF": {k: str(v) for k, v in GTF_FILES.items()},
        "sequence_policy": "source ENST annotations take precedence over fallback rows at the same formal key; protein-name and translation checks remain mandatory; unavailable source ENST fallbacks remain excluded by S2 HGVS validation",
        "selection_counts": selection.annotation_reuse_status.value_counts().to_dict(),
    }
    (OUTPUT / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    (OUTPUT / ".done").write_text(
        json.dumps(
            {
                k: metadata[k]
                for k in ["stage_id", "status", "blocking_qc_status", "run_id", "completed_at_utc"]
            },
            indent=2,
        )
        + "\n"
    )
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    main()
