# Biological logic | RNA editing | S0 Paired RNA calls
# Check that the four REDItools2 nucleotide counts sum to the reported depth and convert
# reverse-oriented calls to the GRCh38 forward strand.
# Use coding strand and reference base to choose the substitution channel.
# Keep the transcript-oriented editing class separate from the genomic allele.

"""Verified REDItools2 helpers imported by the paired RNA editing caller."""

import os

for variable in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[variable] = "1"

import numpy as np  # noqa: E402 - requires runtime setup above
from paired_coordinates import CHANNEL_CLASS, CHANNEL_PRODUCT, CHANNEL_STRAND, CHANNEL_SUBSTRATE  # noqa: E402, F401 - exported to the paired caller

# Parameters. Input and output coordinates are GRCh38, genomic-forward, 1-based.
BASES = "ACGT"
BASE_INDEX = {base: i for i, base in enumerate(BASES)}
SUB = np.array([0, 1, 3, 2], dtype=np.uint8)
PROD = np.array([2, 3, 1, 0], dtype=np.uint8)
MIN_DEPTH, MIN_PRODUCT, CHUNK = 10, 3, 160_000
REPEAT, BLACKLIST, HLA, AF_LOW, AF_COMMON, AF_MISSING, COSMIC = 1, 2, 4, 8, 16, 32, 64
ADDITIONAL_REGION = 128
HEADER = [
    "Region",
    "Position",
    "Ref",
    "Strand",
    "Coverage-q25",
    "MeanQ",
    "BaseCount[A,C,G,T]",
    "AllSubs",
    "Frequency",
]
READ_COLUMNS = [HEADER[k] for k in (0, 1, 2, 3, 4, 6)]
NATIVE_TYPES = {
    "Region": str,
    "Position": "int64",
    "Ref": str,
    "Strand": "int64",
    "Coverage-q25": "int64",
    "BaseCount[A,C,G,T]": str,
}
KEY = [
    "patient_id",
    "event_key",
    "genome_build",
    "chromosome",
    "position_1based",
    "genome_ref",
    "transcript_strand",
    "genomic_substrate",
    "genomic_product",
    "editing_class",
]


def coding_labels(flat, orientation, coding):
    labels = np.zeros(len(flat), dtype=np.uint32)
    for strand, tag in [(1, "plus"), (2, "minus")]:
        ix = np.flatnonzero(orientation == strand)
        starts, ends, values = (coding[tag + "_" + col] for col in ("start", "end", "label"))
        if not len(starts) or not len(ix):
            continue
        interval = np.searchsorted(starts, flat[ix], side="right") - 1
        covered = (interval >= 0) & (flat[ix] < ends[np.maximum(interval, 0)])
        labels[ix[covered]] = values[interval[covered]]
    return labels


def candidate_channels(reference_base, orientation, coding_positions, reference_only):
    """Select allowed substitutions before accessing substrate or product read counts."""
    if reference_only:
        strand_ok = ((orientation == 1) & (reference_base < 2)) | (
            (orientation == 2) & (reference_base >= 2)
        )
        selected = np.flatnonzero(coding_positions & strand_ok)
        # A->G, C->T, G->A and T->C map to channel 0, 1, 3 and 2 respectively.
        by_reference = np.array([0, 1, 3, 2], dtype=np.uint8)
        yield selected, by_reference[reference_base[selected]]
    else:
        for channel in (0, 1):
            code = 2 * (orientation == 2).astype(np.uint8) + channel
            selected = np.flatnonzero(coding_positions & (PROD[code] != reference_base))
            yield selected, code[selected]


def forward_counts(frame):
    native = frame["BaseCount[A,C,G,T]"]
    if not native.str.fullmatch(r"\[\s*\d+\s*,\s*\d+\s*,\s*\d+\s*,\s*\d+\s*\]").all():
        raise ValueError("Invalid REDItools2 A/C/G/T count vector")
    all_counts = np.fromstring(
        ",".join(native).replace("[", "").replace("]", ""), sep=",", dtype=np.int64
    ).reshape(-1, 4)
    depth = frame["Coverage-q25"].to_numpy()
    if not np.array_equal(all_counts.sum(axis=1), depth):
        raise ValueError("Native coverage differs from the base-count sum")
    strand = frame.Strand.to_numpy()
    if not np.isin(strand, [0, 1, 2]).all():
        raise ValueError("Unknown native REDItools2 Strand")
    ref = frame.Ref.map(BASE_INDEX).fillna(4).to_numpy(dtype=np.uint8)
    reverse = strand == 0
    all_counts[reverse] = all_counts[reverse, ::-1]
    ref[reverse & (ref < 4)] = 3 - ref[reverse & (ref < 4)]
    return ref, all_counts


def tissue_counts(frame, counts, row_numbers, sub, prod, role):
    ix = np.arange(len(frame))
    values = {f"{b}_{role}": counts[:, i] for i, b in enumerate(BASES)}
    values.update(
        {
            f"coverage_{role}": frame["Coverage-q25"].to_numpy(),
            f"s_{role}": counts[ix, sub],
            f"p_{role}": counts[ix, prod],
            f"source_row_{role}": row_numbers,
            f"native_strand_{role}": frame.Strand.to_numpy(),
        }
    )
    return values


def locate(frame, lookup, last):
    pos = frame.Position.to_numpy()
    if (pos < 1).any():
        raise ValueError("Invalid 1-based coordinate")
    ix = lookup.index.get_indexer(frame.Region)
    if (ix < 0).any():
        raise ValueError(f"Unknown sequence name: {frame.Region.iloc[np.flatnonzero(ix < 0)[0]]}")
    if (pos > lookup.length.to_numpy()[ix]).any():
        raise ValueError("Position outside FASTA contig")
    for chrom, indices in frame.groupby("Region", sort=False).indices.items():
        local = pos[indices]
        if local[0] <= last.get(chrom, 0) or (local[1:] <= local[:-1]).any():
            raise ValueError(f"Duplicate or unsorted native coordinate: {chrom}")
        last[chrom] = int(local[-1])
    return ix, (lookup.offset.to_numpy()[ix] + pos - 1).astype(np.uint32)
