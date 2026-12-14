# Biological logic | RNA editing | S0 Paired RNA calls
# Associate each registered patient with the two tissue samples and build
# strand-aware GRCh38 site identities.
# Genomic A>G on the plus strand and T>C on the minus strand both encode A-to-I in
# transcript orientation.
# Preserve the forward allele and one-based site in the event key.

"""Registered sample identities and the GRCh38 event representation shared by pairing and frequencies."""

from pathlib import Path

import numpy as np
import pandas as pd


GENOME_BUILD = "GRCh38"
BASES = np.array(list("ACGT"))
CHANNEL_STRAND = np.array(["+", "+", "-", "-"])
CHANNEL_SUBSTRATE = np.array(["A", "C", "T", "G"])
CHANNEL_PRODUCT = np.array(["G", "T", "C", "A"])
CHANNEL_CLASS = np.array(["A-to-I", "C-to-U", "A-to-I", "C-to-U"])
DISCOVERY_ROLE = "discovery_DNA_RNA"
EXTENSION_ROLE = "extension_RNA_only"


def read_roster(path):
    columns = ["study", "patient_id", "cohort_role", "tumor_sample_id", "adjacent_sample_id"]
    roster = pd.read_csv(path, sep="\t", dtype=str, usecols=columns)
    samples = pd.concat([roster.tumor_sample_id, roster.adjacent_sample_id])
    if (
        roster[columns].isna().any().any()
        or not roster.patient_id.is_unique
        or not samples.is_unique
    ):
        raise ValueError("Missing or duplicated patient/tissue identities in the paired manifest")
    if not roster.cohort_role.isin([DISCOVERY_ROLE, EXTENSION_ROLE]).all():
        raise ValueError("Unexpected editing cohort role")
    return roster


def read_reference(directory):
    directory = Path(directory)
    contigs = pd.read_csv(directory / "reference_contigs.tsv", sep="\t", dtype={"chromosome": str})
    offsets = contigs.offset.to_numpy(dtype=np.int64)
    lengths = contigs.length.to_numpy(dtype=np.int64)
    if not contigs.chromosome.is_unique or not np.array_equal(
        offsets, np.r_[0, lengths.cumsum()[:-1]]
    ):
        raise ValueError("Contig identities or offsets do not match the GRCh38 reference layout")
    packed = np.memmap(directory / "grch38_v49_base_strands.bin", dtype=np.uint8, mode="r")
    if len(packed) != lengths.sum() or len(packed) >= 2**32:
        raise ValueError("Reference index length disagrees with the recorded GRCh38 contigs")
    return contigs.chromosome.to_numpy(), offsets, packed


def coordinate_columns(flat, reference):
    names, offsets, packed = reference
    contig = np.searchsorted(offsets, flat, side="right") - 1
    code = packed[flat] & 7
    if np.any(code >= 4):
        raise ValueError("Called coordinate does not have an unambiguous FASTA base")
    return {
        "genome_build": GENOME_BUILD,
        "chromosome": names[contig],
        "position_1based": flat.astype(np.int64) - offsets[contig] + 1,
        "genome_ref": BASES[code],
    }


def event_columns(keys, reference):
    flat = keys // np.uint64(4)
    channel = (keys % np.uint64(4)).astype(np.uint8)
    fields = coordinate_columns(flat, reference)
    annotated = reference[2][flat]
    exon = (annotated >> 5) & 3
    gene = (annotated >> 3) & 3
    orientation = np.where(exon > 0, exon, gene)
    if not np.array_equal(orientation, np.where(channel < 2, 1, 2)):
        raise ValueError("Editing channel conflicts with the unique GENCODE exon/gene strand")
    fields.update(
        transcript_strand=CHANNEL_STRAND[channel],
        genomic_substrate=CHANNEL_SUBSTRATE[channel],
        genomic_product=CHANNEL_PRODUCT[channel],
        editing_class=CHANNEL_CLASS[channel],
    )
    return fields
