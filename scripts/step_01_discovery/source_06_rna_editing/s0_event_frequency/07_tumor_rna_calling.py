# Biological logic | RNA editing | S0 Paired RNA calls
# Nominate tumor substitutions in eligible coding regions, then query the exact
# allele in the paired normal.
# Each tissue requires total depth ≥10, ALT ≥3, REF >0 and ALT/(REF+ALT) from 0.10
# through 0.90 inclusive.
# Keep tumor-positive, normal-negative pairs and record why a missing or undercovered normal did
# not meet the positive gate.

"""Call exact editing-compatible substitutions from paired REDItools2 counts."""

import importlib
from pathlib import Path
import sys

import numpy as np
import pandas as pd


# Reuse the verified REDItools2 parsing, coordinate, and coding annotation primitives.
NOMINATION_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(NOMINATION_DIR))
NATIVE = importlib.import_module("12_call_discovery_tumor_first")

TUMOR_READ_FIELDS = [
    name + "_T"
    for name in (
        "A",
        "C",
        "G",
        "T",
        "coverage",
        "s",
        "p",
        "source_row",
        "native_strand",
    )
]
ADJACENT_OBSERVATION_FIELDS = [
    name + "_N"
    for name in (
        "coverage",
        "source_row",
        "native_strand",
        "A",
        "C",
        "G",
        "T",
    )
]
TUMOR_COLUMNS = [
    *NATIVE.KEY,
    "coding_annotation_id",
    "public_target_state",
    "gnomad_status",
    "gnomad_common_target",
    "cosmic_target",
    "cosmic_contig_represented",
    *TUMOR_READ_FIELDS,
]
REGIONAL_MASK = NATIVE.REPEAT | NATIVE.BLACKLIST | NATIVE.HLA | NATIVE.ADDITIONAL_REGION


def native_chunks(path, chunk_size):
    header = pd.read_csv(path, sep="\t", nrows=0).columns.to_list()
    if header[: len(NATIVE.HEADER)] != NATIVE.HEADER:
        raise ValueError(f"Unexpected REDItools2 header: {path}")
    return pd.read_csv(
        path,
        sep="\t",
        usecols=NATIVE.READ_COLUMNS,
        dtype=NATIVE.NATIVE_TYPES,
        chunksize=chunk_size,
        keep_default_na=False,
    )


def check_row_count(patient, tissue, observed):
    field = f"{tissue}_native_n_rows"
    expected = patient.get(field)
    if expected is None or pd.isna(expected) or expected == "":
        return
    if int(expected) != observed:
        raise ValueError(f"{tissue} row count differs from its manifest")


def tissue_status(
    depth, ref, alt, min_depth, min_alt, min_fraction, max_fraction, report_reasons=True
):
    """Return exact count-based status with inclusive rational fraction endpoints."""
    numerator_lo, denominator_lo = min_fraction
    numerator_hi, denominator_hi = max_fraction
    denominator = ref + alt
    failed_conditions = (
        depth < min_depth,
        ref == 0,
        alt < min_alt,
        denominator_lo * alt < numerator_lo * denominator,
        denominator_hi * alt > numerator_hi * denominator,
    )
    if not report_reasons:
        return ~np.logical_or.reduce(failed_conditions), None
    reasons = np.select(
        failed_conditions,
        [
            "low_depth",
            "zero_substrate",
            "too_few_product_reads",
            "fraction_below_minimum",
            "fraction_above_maximum",
        ],
        default="positive",
    )
    return reasons == "positive", reasons


def call_pair(
    patient,
    reference_dir,
    filter_dir,
    coding_dir,
    allowed_contigs,
    min_depth,
    min_alt,
    min_fraction_num,
    min_fraction_den,
    max_fraction_num,
    max_fraction_den,
    chunk_size=160_000,
):
    """Scan the tumor first and measure its positive alleles in paired adjacent RNA."""
    reference_dir, filter_dir, coding_dir = map(Path, (reference_dir, filter_dir, coding_dir))
    patient_id = patient["patient_id"]
    min_fraction = min_fraction_num, min_fraction_den
    max_fraction = max_fraction_num, max_fraction_den
    if (
        min_depth < 1
        or min_alt < 1
        or chunk_size < 1
        or min_fraction_den < 1
        or max_fraction_den < 1
        or not 0 <= min_fraction_num <= min_fraction_den
        or not 0 <= max_fraction_num <= max_fraction_den
        or min_fraction_num * max_fraction_den > max_fraction_num * min_fraction_den
    ):
        raise ValueError("Invalid paired RNA depth or fraction thresholds")

    ref_table = pd.read_csv(reference_dir / "reference_contigs.tsv", sep="\t").set_index(
        "chromosome"
    )
    size = int(ref_table.length.sum())
    if (
        not ref_table.index.is_unique
        or ref_table.offset.tolist() != [0, *ref_table.length.cumsum().iloc[:-1]]
        or not 0 < size < 2**32
    ):
        raise ValueError("Invalid GRCh38 reference contig layout")
    allow = set(allowed_contigs)
    if not allow or not allow.issubset(ref_table.index):
        raise ValueError("Calling contigs must form a nonempty subset of the reference")
    contig_allowed = ref_table.index.isin(allow)
    genome = np.memmap(reference_dir / "grch38_v49_base_strands.bin", dtype=np.uint8, mode="r")
    public_masks = np.memmap(filter_dir / "public_region_flags.bin", dtype=np.uint8, mode="r")
    if len(genome) != size or len(public_masks) != size:
        raise ValueError("Reference and filter files must match contig offsets")
    indexed = pd.read_csv(filter_dir / "public_contigs.tsv", sep="\t").set_index("chromosome")
    gnomad_indexed = indexed.loc[ref_table.index, "gnomad_indexed"].to_numpy(dtype=bool)
    cosmic_contigs = set(pd.read_csv(coding_dir / "cosmic_contigs.tsv", sep="\t").chromosome)
    with np.load(coding_dir / "coding_index.npz", allow_pickle=False) as index:
        coding = {key: index[key] for key in index.files}
    member = pd.read_csv(
        coding_dir / "coding_annotation_genes.tsv", sep="\t", keep_default_na=False
    )
    by_label = member.groupby("coding_annotation_id", sort=False)
    gene_ids = by_label.gene_id.agg(";".join)
    gene_symbols = by_label.gene_symbol.agg(";".join)
    exon_ids = (
        member.loc[member.overlaps_exon]
        .groupby("coding_annotation_id", sort=False)
        .gene_id.agg(";".join)
    )

    qc = dict.fromkeys(
        (
            "tumor_native_rows",
            "tumor_out_of_scope_contig_rows",
            "unique_strand_positions",
            "region_pass_unique_strand_positions",
            "same_strand_coding_gene_positions",
            "eligible_channels_after_reference_product",
            "normal_stream_rows",
        ),
        0,
    )
    tumor_tables, last = [], {}
    for frame in native_chunks(patient["tumor_table"], chunk_size):
        source_rows = qc["tumor_native_rows"] + 1 + np.arange(len(frame))
        qc["tumor_native_rows"] += len(frame)
        contig, flat = NATIVE.locate(frame, ref_table, last)
        in_scope = contig_allowed[contig]
        qc["tumor_out_of_scope_contig_rows"] += int((~in_scope).sum())
        if not in_scope.any():
            continue
        frame = frame.iloc[np.flatnonzero(in_scope)]
        contig, flat, source_rows = contig[in_scope], flat[in_scope], source_rows[in_scope]
        packed = genome[flat]
        ref = packed & 7
        observed_ref, counts = NATIVE.forward_counts(frame)
        if (observed_ref >= 4).any() or not np.array_equal(observed_ref, ref):
            raise ValueError("Tumor REDItools2 REF disagrees with FASTA")
        exon, gene = (packed >> 5) & 3, (packed >> 3) & 3
        orientation = np.where(exon > 0, exon, gene)
        unique_strand = (orientation == 1) | (orientation == 2)
        flags = public_masks[flat]
        region_pass = unique_strand & ((flags & REGIONAL_MASK) == 0)
        labels = NATIVE.coding_labels(flat, orientation, coding)
        coding_positions = region_pass & (labels > 0)
        qc["unique_strand_positions"] += int(unique_strand.sum())
        qc["region_pass_unique_strand_positions"] += int(region_pass.sum())
        qc["same_strand_coding_gene_positions"] += int(coding_positions.sum())
        selected, channel = next(
            NATIVE.candidate_channels(ref, orientation, coding_positions, True)
        )
        qc["eligible_channels_after_reference_product"] += len(selected)
        positive, _ = tissue_status(
            frame["Coverage-q25"].to_numpy()[selected],
            counts[selected, NATIVE.SUB[channel]],
            counts[selected, NATIVE.PROD[channel]],
            min_depth,
            min_alt,
            min_fraction,
            max_fraction,
            report_reasons=False,
        )
        if not positive.any():
            continue
        selected, channel = selected[positive], channel[positive]
        data = frame.iloc[selected]
        selected_flags = flags[selected]
        af_common = (selected_flags & NATIVE.AF_COMMON) != 0
        gnomad_status = np.select(
            [
                ~gnomad_indexed[contig[selected]],
                af_common,
                (selected_flags & NATIVE.AF_LOW) != 0,
                (selected_flags & NATIVE.AF_MISSING) != 0,
            ],
            ["contig_not_indexed", "numeric_AF_ge_0.01", "numeric_AF_lt_0.01", "exact_AF_missing"],
            default="no_exact_allele",
        )
        tumor_tables.append(
            pd.DataFrame(
                dict(
                    patient_id=patient_id,
                    event_key=flat[selected].astype(np.uint64) * 4 + channel,
                    genome_build="GRCh38",
                    chromosome=data.Region.to_numpy(),
                    position_1based=data.Position.to_numpy(),
                    genome_ref=NATIVE.CHANNEL_SUBSTRATE[channel],
                    transcript_strand=NATIVE.CHANNEL_STRAND[channel],
                    genomic_substrate=NATIVE.CHANNEL_SUBSTRATE[channel],
                    genomic_product=NATIVE.CHANNEL_PRODUCT[channel],
                    editing_class=NATIVE.CHANNEL_CLASS[channel],
                    coding_annotation_id=labels[selected],
                    public_target_state="direct_Fasta_substrate",
                    gnomad_status=gnomad_status,
                    gnomad_common_target=af_common,
                    cosmic_target=(selected_flags & NATIVE.COSMIC) != 0,
                    cosmic_contig_represented=data.Region.isin(cosmic_contigs).to_numpy(),
                    **NATIVE.tissue_counts(
                        data,
                        counts[selected],
                        source_rows[selected],
                        NATIVE.SUB[channel],
                        NATIVE.PROD[channel],
                        "T",
                    ),
                )
            )
        )
    check_row_count(patient, "tumor", qc["tumor_native_rows"])
    if tumor_tables:
        targets = pd.concat(tumor_tables, ignore_index=True).sort_values(
            "event_key", ignore_index=True
        )
    else:
        targets = pd.DataFrame(columns=TUMOR_COLUMNS)
        targets["event_key"] = targets.event_key.astype(np.uint64)
    if not targets.event_key.is_unique:
        raise ValueError("A patient has duplicate tumor-positive positions")
    targets["protein_coding_gene_ids"] = targets.coding_annotation_id.map(gene_ids)
    targets["protein_coding_gene_symbols"] = targets.coding_annotation_id.map(gene_symbols)
    targets["protein_coding_exon_gene_ids"] = targets.coding_annotation_id.map(exon_ids).fillna("")
    if (
        targets.protein_coding_gene_ids.isna().any()
        or targets.protein_coding_gene_symbols.isna().any()
    ):
        raise ValueError("Unknown protein-coding annotation")

    targets["flat"] = (targets.event_key.to_numpy(dtype=np.uint64) // 4).astype(np.uint32)
    selected_flats = targets.flat.to_numpy()
    adjacent_tables, last = [], {}
    for frame in native_chunks(patient["adjacent_table"], chunk_size):
        source_rows = qc["normal_stream_rows"] + 1 + np.arange(len(frame))
        qc["normal_stream_rows"] += len(frame)
        _, flat = NATIVE.locate(frame, ref_table, last)
        if not len(selected_flats):
            continue
        lookup = np.searchsorted(selected_flats, flat)
        matched = (lookup < len(selected_flats)) & (
            selected_flats[np.minimum(lookup, len(selected_flats) - 1)] == flat
        )
        selected = np.flatnonzero(matched)
        if not len(selected):
            continue
        frame = frame.iloc[selected]
        observed_ref, counts = NATIVE.forward_counts(frame)
        if not np.array_equal(observed_ref, genome[flat[selected]] & 7):
            raise ValueError("Adjacent REDItools2 REF disagrees with FASTA")
        adjacent_tables.append(
            pd.DataFrame(
                dict(
                    flat=flat[selected],
                    coverage_N=frame["Coverage-q25"].to_numpy(),
                    source_row_N=source_rows[selected],
                    native_strand_N=frame.Strand.to_numpy(),
                    **{base + "_N": counts[:, i] for i, base in enumerate(NATIVE.BASES)},
                )
            )
        )
    check_row_count(patient, "adjacent", qc["normal_stream_rows"])
    if adjacent_tables:
        adjacent = pd.concat(adjacent_tables, ignore_index=True)
    else:
        adjacent = pd.DataFrame(
            {
                "flat": pd.Series(dtype=np.uint32),
                **{field: pd.Series(dtype="Int64") for field in ADJACENT_OBSERVATION_FIELDS},
            }
        )
    targets = targets.merge(adjacent, on="flat", how="left", validate="one_to_one")
    targets["N_record_returned"] = targets.source_row_N.notna()
    counts = targets[[base + "_N" for base in NATIVE.BASES]].fillna(0).to_numpy(dtype=np.int64)
    channel = targets.event_key.to_numpy(dtype=np.uint64) % 4
    rows = np.arange(len(targets))
    ref, alt = counts[rows, NATIVE.SUB[channel]], counts[rows, NATIVE.PROD[channel]]
    positive_n, outcome = tissue_status(
        targets.coverage_N.fillna(0).to_numpy(dtype=np.int64),
        ref,
        alt,
        min_depth,
        min_alt,
        min_fraction,
        max_fraction,
    )
    targets["s_N"], targets["p_N"] = ref, alt
    targets.loc[~targets.N_record_returned, ["s_N", "p_N"]] = pd.NA
    for field in [*ADJACENT_OBSERVATION_FIELDS, "s_N", "p_N"]:
        targets[field] = targets[field].astype("Int64")
    targets["positive_N"] = targets.N_record_returned.to_numpy() & positive_n
    targets["N_reason"] = np.where(targets.N_record_returned, outcome, "no_returned_record")
    targets["tumor_sample_id"] = patient["tumor_sample_id"]
    targets["adjacent_sample_id"] = patient["adjacent_sample_id"]
    targets["genomic_product_equals_reference"] = False
    t_only = targets.loc[~targets.positive_N].reset_index(drop=True)
    qc.update(
        patient_id=patient_id,
        tumor_sample_id=patient["tumor_sample_id"],
        adjacent_sample_id=patient["adjacent_sample_id"],
        reference_rule="FASTA_substrate",
        tumor_positive_events=len(targets),
        tumor_positive_coordinates=len(selected_flats),
        Tpos_Npos=len(targets) - len(t_only),
        Tpos_Nneg=len(t_only),
        normal_target_positions_returned=len(adjacent),
    )
    return t_only, qc
