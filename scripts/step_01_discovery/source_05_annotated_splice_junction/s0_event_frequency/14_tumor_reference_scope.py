# Biological logic | Annotated splice junctions | S0 Event frequency
# Build the exact annotated reference junctions from transcripts with median tumor
# TPM ≥10 in at least one study.
# Include zero-expression tumors in that median.
# This defines the comparison set for usage and does not limit S1 to a single carrier
# or replace the stricter S4 gate.

"""14: Cohort-expressed transcript and exact junction scope for tumor references."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

# =============================================================================
# Parameters
# =============================================================================
MIN_TRANSCRIPT_MEDIAN_TPM = 10.0
MAX_EXPRESSION_WORKERS = 4
OUTPUT_FILES = {
    "tumor_isoform_manifest": "01_tumor_isoform_manifest.tsv",
    "transcript_study_medians": "02_transcript_study_medians.tsv.gz",
    "expressed_reference_transcripts": "03_expressed_reference_transcripts.tsv",
    "expressed_transcript_junction_map": "04_expressed_transcript_junction_map.tsv.gz",
    "tumor_reference_junctions": "05_tumor_reference_junctions.tsv",
}
COORDINATES = ["chromosome", "strand", "intron_start_1based", "intron_end_1based"]


def tumor_isoform_manifest(paired: pd.DataFrame) -> pd.DataFrame:
    """Use registered tumor RSEM paths; no normal expression input is required."""
    tumors = paired.loc[
        paired.sample_role.eq("Tumor"), ["study", "patient_id", "sample_id", "rsem_gene_path"]
    ].copy()
    if tumors.empty or tumors.sample_id.duplicated().any() or tumors.patient_id.duplicated().any():
        raise ValueError("Reference expression requires one registered tumor per patient")
    if tumors.study.isna().any() or tumors.study.astype(str).str.strip().eq("").any():
        raise ValueError("Tumor reference expression requires an explicit study")
    if not tumors.rsem_gene_path.str.endswith(".genes.results").all():
        raise ValueError("Expected registered RSEM .genes.results paths")
    tumors["rsem_isoform_path"] = tumors.rsem_gene_path.str.replace(
        ".genes.results", ".isoforms.results", regex=False
    )
    for path in map(Path, tumors.rsem_isoform_path):
        if not path.is_file():
            raise FileNotFoundError(f"Tumor reference expression input missing: {path}")
    return tumors.sort_values(["study", "sample_id"]).reset_index(drop=True)


def read_transcript_tpm(path: str, transcripts: pd.DataFrame) -> np.ndarray:
    """Align versioned RSEM identifiers to strict GTF transcripts, retaining zeros."""
    table = pd.read_csv(path, sep="\t", usecols=["transcript_id", "gene_id", "TPM"])
    # Registered RSEM headers have ENST.version_name / ENSG.version_name suffixes.
    # Remove only the documented name suffix; retain the version.
    table["transcript_id"] = table.transcript_id.str.split("_", n=1).str[0]
    table["gene_id"] = table.gene_id.str.split("_", n=1).str[0]
    values = table.TPM.to_numpy(dtype=np.float64)
    if (
        not np.isfinite(values).all()
        or (values < 0).any()
        or table.transcript_id.duplicated().any()
    ):
        raise ValueError(f"Invalid transcript TPM or duplicate transcript ID: {path}")
    selected = table.set_index("transcript_id").reindex(transcripts.transcript_id)
    if selected.TPM.isna().any():
        raise ValueError(f"RSEM is missing required GTF transcript identifiers: {path}")
    if not np.array_equal(selected.gene_id.to_numpy(), transcripts.gene_id.to_numpy()):
        raise ValueError(f"RSEM/GTF transcript-gene mapping differs: {path}")
    return selected.TPM.to_numpy(dtype=np.float64)


def build_tumor_reference_scope(
    paired: pd.DataFrame,
    feature_index: pd.DataFrame,
    dictionary: pd.DataFrame,
    output_root: Path,
    threads: int = 1,
) -> dict[str, object]:
    """Any-study median TPM gate affects tumor reference candidates only."""
    manifest = tumor_isoform_manifest(paired)
    transcripts = (
        feature_index.loc[
            feature_index.feature.eq("transcript")
            & feature_index.gene_type.eq("protein_coding")
            & feature_index.transcript_type.eq("protein_coding")
            & ~feature_index.chromosome.isin(["chrM", "MT", "M"]),
            [
                "transcript_id",
                "gene_id",
                "gene_name",
                "chromosome",
                "strand",
                "start",
                "end",
                "gene_type",
                "transcript_type",
            ],
        ]
        .sort_values("transcript_id")
        .reset_index(drop=True)
    )
    if transcripts.transcript_id.duplicated().any():
        raise ValueError("GTF transcript features must have unique versioned IDs")
    workers = min(int(threads), MAX_EXPRESSION_WORKERS)
    if workers < 1:
        raise ValueError("Expression worker count must be positive")
    median_columns, pass_columns, study_counts = [], [], {}
    # Process one biological study at a time to bound the expression matrix.
    for study, group in manifest.groupby("study", sort=True):
        matrix = np.empty((len(transcripts), len(group)), dtype=np.float64)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = [
                pool.submit(read_transcript_tpm, path, transcripts)
                for path in group.rsem_isoform_path
            ]
            for column, future in enumerate(futures):
                matrix[:, column] = future.result()
                print(
                    f"Tumor reference TPM: study={study} completed={column + 1}/{len(group)}",
                    flush=True,
                )
        median_column, pass_column = f"median_TPM_{study}", f"pass_{study}"
        transcripts[median_column] = np.median(matrix, axis=1)
        transcripts[pass_column] = transcripts[median_column].ge(MIN_TRANSCRIPT_MEDIAN_TPM)
        median_columns.append(median_column)
        pass_columns.append(pass_column)
        study_counts[str(study)] = len(group)
        print(f"Tumor reference expression: {study}, {len(group)} samples", flush=True)
    transcripts["n_studies_median_ge10"] = transcripts[pass_columns].sum(axis=1)
    transcripts["pass_any_study"] = transcripts[pass_columns].any(axis=1)
    selected = transcripts.loc[transcripts.pass_any_study].copy()
    # Exact transcript ownership, not merely containment in a transcript span.
    junction_map = dictionary.merge(
        selected[["transcript_id", "gene_id"]],
        on=["transcript_id", "gene_id"],
        how="inner",
        validate="many_to_one",
    )
    physical = (
        junction_map[COORDINATES].drop_duplicates().sort_values(COORDINATES).reset_index(drop=True)
    )
    physical["junction_id"] = (
        "SJ_"
        + physical.chromosome
        + "_"
        + physical.intron_start_1based.astype(str)
        + "_"
        + physical.intron_end_1based.astype(str)
        + "_"
        + physical.strand.map({"+": "plus", "-": "minus"})
    )
    outputs = dict(zip(OUTPUT_FILES, [manifest, transcripts, selected, junction_map, physical]))
    output_root = Path(output_root)
    output_root.mkdir(parents=True, exist_ok=True)
    for key, frame in outputs.items():
        frame.to_csv(output_root / OUTPUT_FILES[key], sep="\t", index=False)
        print(
            f"OUTPUT_WRITTEN path={output_root / OUTPUT_FILES[key]} rows={len(frame)} bytes={(output_root / OUTPUT_FILES[key]).stat().st_size}",
            flush=True,
        )
    return {
        "reference_expression_study_sample_counts": study_counts,
        "reference_expression_rule": "any_tumor_study_median_TPM>=10",
        "reference_expression_workers": workers,
        "reference_scope_row_counts": {key: len(frame) for key, frame in outputs.items()},
    }
