#!/usr/bin/env python3
# Biological logic | RNA editing | S0 Paired RNA calls
# Start with tumor-positive, normal-negative RNA sites.
# Exclude the exact target allele flagged as common by gnomAD or present in COSMIC, and A-to-I
# sites with GTEx support in REDIportal.
# Apply personal DNA evidence only when enabled.
# Keep every registered pair in the QC table, including patients with no retained site.

"""Call tumor-first RNA editing from registered paired REDItools2 tables."""

from concurrent.futures import ProcessPoolExecutor
import gzip
import importlib
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

for thread_variable in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[thread_variable] = "1"

import numpy as np  # noqa: E402 - requires runtime setup above
import pandas as pd  # noqa: E402 - requires runtime setup above


# Parameters
INPUT_DIR = os.environ.get("EDITING_S0_INPUT_DIR")
OUTPUT_DIR = os.environ.get("EDITING_S0_OUTPUT_ROOT")
PAIR_MANIFEST = os.environ.get("EDITING_PAIRED_MANIFEST")
DNA_MANIFEST = os.environ.get("EDITING_DNA_MANIFEST")
DNA_FILTER_ENABLED = {"0": False, "1": True}[os.environ.get("EDITING_DNA_FILTER", "0")]
N_WORKERS = int(os.environ.get("EDITING_S0_WORKERS", "16"))
ALLOWED_CONTIGS = tuple([f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"])
MIN_COVERAGE = 10
MIN_ALT_READS = 3
MIN_RATIO = (1, 10)
MAX_RATIO = (9, 10)
RNA_CHUNK_ROWS = 160_000
GTEX_RELEASE_ROWS = 15_680_832

COLUMNS = {
    "genomic_substrate": "genomic_ref",
    "genomic_product": "genomic_alt",
    "transcript_strand": "strand",
}
PAIR_FIELDS = [
    "patient_id",
    "tumor_sample_id",
    "adjacent_sample_id",
    "tumor_table",
    "adjacent_table",
]


SOURCE_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SOURCE_ROOT))
RNA = importlib.import_module("s0_event_frequency.07_tumor_rna_calling")
DNA = importlib.import_module("s0_event_frequency.08_patient_dna")


def gtex_positive_index(table, contigs, aliases, expected_rows=GTEX_RELEASE_ROWS):
    """Read the pinned table once and encode exact A-to-I positives on accepted contigs."""
    layout = contigs.set_index("chromosome")[["offset", "length"]]
    offsets = {name: (offset, length) for name, offset, length in layout.itertuples(name=None)}
    codes = {("A", "G", "+"): 0, ("T", "C", "-"): 2}
    buf = np.empty(expected_rows, dtype=np.uint64)
    size = 0
    observed = 0
    current = None
    coordinates = None
    with gzip.open(table, "rt", encoding="utf-8") as stream:
        header = stream.readline().rstrip("\r\n").split("\t")
        if header[:6] != ["Accession", "Region", "Position", "Ref", "Ed", "Strand"]:
            raise ValueError("Unexpected REDIportal v3 human GRCh38 header")
        count = header.index("nSamples")
        for observed, line in enumerate(stream, 1):
            prefix = line.split("\t", 3)
            region = prefix[1]
            if region != current:
                name = aliases.get(region, region)
                coordinates = offsets.get(name) if name in ALLOWED_CONTIGS else None
                current = region
            if coordinates is None:
                continue
            fields = line.split("\t", count + 1)
            genotype = tuple(fields[3:6])
            if int(fields[count]) > 0:
                offset, length = coordinates
                pos = int(fields[2])
                if not 1 <= pos <= length:
                    raise ValueError(f"GTEx position outside the GRCh38 contig at row {observed}")
                if genotype not in codes:
                    raise ValueError(
                        f"Unexpected GTEx-positive substitution at database row {observed}"
                    )
                if size >= len(buf):
                    raise ValueError("REDIportal contains more rows than the pinned reference")
                buf[size] = 4 * (offset + pos - 1) + codes[genotype]
                size += 1
    if observed != expected_rows:
        raise ValueError(f"Expected {expected_rows:,} REDIportal rows, found {observed:,}")
    return np.unique(buf[:size])


def gtex_hits(event_keys, database_keys):
    """Vectorized search on the sorted integer representation of the same exact allele."""
    ids = np.asarray(event_keys, dtype=np.uint64)
    if not len(database_keys):
        return np.zeros(len(ids), dtype=bool)
    matches = database_keys.searchsorted(ids)
    nearest = np.minimum(matches, len(database_keys) - 1)
    return (matches < len(database_keys)) & (database_keys[nearest] == ids)


def load_run(input_dir, manifest):
    inputs = pd.read_csv(manifest, sep="\t", dtype=str, keep_default_na=False)
    if (
        set(PAIR_FIELDS) - set(inputs.columns)
        or inputs.empty
        or inputs[PAIR_FIELDS].eq("").any().any()
    ):
        raise ValueError("Provide the complete registered RNA pair roster")
    if (
        not inputs.patient_id.is_unique
        or not pd.concat([inputs.tumor_sample_id, inputs.adjacent_sample_id]).is_unique
    ):
        raise ValueError("Duplicate patient or tissue sample in the RNA pair roster")
    source_ids = set()
    for column in ("tumor_table", "adjacent_table"):
        files = []
        for value in inputs[column]:
            path = (input_dir / value).resolve()
            if not path.is_file():
                raise FileNotFoundError(f"Missing registered REDItools file in {column}: {path}")
            status = path.stat()
            # Resolve aliases and symlinks first. Also detect hardlinks where inode IDs are available.
            identity = (
                (status.st_dev, status.st_ino) if status.st_ino else os.path.normcase(str(path))
            )
            if identity in source_ids:
                raise ValueError("The same native RNA table is registered for more than one tissue")
            source_ids.add(identity)
            files.append(str(path))
        inputs[column] = files
    return inputs


def initialize_patient_worker(
    reference_dir,
    filter_dir,
    coding_dir,
    sources,
    aliases,
    dna_lengths,
    database_path,
    staging_dir,
    dna_filter_enabled,
):
    """Share the sorted GTEx keys across processes and keep state local to each worker."""
    global PATIENT_INPUTS
    database = np.load(database_path, mmap_mode="r", allow_pickle=False)
    PATIENT_INPUTS = (
        reference_dir,
        filter_dir,
        coding_dir,
        sources,
        aliases,
        dna_lengths,
        database,
        staging_dir,
        dna_filter_enabled,
    )


def call_and_write_patient(task):
    number, patient = task
    (
        reference_dir,
        filter_dir,
        coding_dir,
        sources,
        aliases,
        dna_lengths,
        database,
        staging_dir,
        dna_filter_enabled,
    ) = PATIENT_INPUTS
    rows, qc = RNA.call_pair(
        patient,
        reference_dir,
        filter_dir,
        coding_dir,
        ALLOWED_CONTIGS,
        MIN_COVERAGE,
        MIN_ALT_READS,
        *MIN_RATIO,
        *MAX_RATIO,
        chunk_size=RNA_CHUNK_ROWS,
    )
    rows["exclude_gtex_edited"] = gtex_hits(rows.event_key, database)
    a_to_i = rows.editing_class.eq("A-to-I")
    if (rows.exclude_gtex_edited & ~a_to_i).any():
        raise ValueError("A C-to-U call matched the A-to-I GTEx exclusion key")
    rows["gtex_status"] = np.select(
        [~a_to_i, rows.exclude_gtex_edited],
        ["outside_a_to_i_scope", "exact_gtex_detection"],
        default="no_exact_gtex_positive",
    )
    public_pass = ~(rows.gnomad_common_target | rows.cosmic_target | rows.exclude_gtex_edited)
    passed = rows.loc[public_pass]
    dna = DNA.review_dna(
        passed,
        sources.get(patient["patient_id"], ()),
        aliases,
        dna_lengths,
        enabled=dna_filter_enabled,
    )
    rows = rows.join(dna, validate="one_to_one")
    not_reviewed = ~public_pass
    for col in ["normal_DNA_status", "tumor_DNA_status"]:
        rows.loc[not_reviewed, col] = "excluded_before_dna"
    dna_positive = rows.exclude_personal_DNA_product.eq(True).fillna(False).astype(bool)
    rows["exclude_personal_DNA_product"] = dna_positive
    rows["passed_final"] = public_pass & ~dna_positive
    qc.update(
        {
            "n_tpos_nneg": len(rows),
            "n_gnomad_common": int(rows.gnomad_common_target.sum()),
            "n_cosmic_hit": int(rows.cosmic_target.sum()),
            "n_gtex_hit": int(rows.exclude_gtex_edited.sum()),
            "n_personal_dna_excluded": int(dna_positive.sum()),
            "n_passed_final": int(rows.passed_final.sum()),
        }
    )
    rows.rename(columns=COLUMNS, inplace=True)
    member = staging_dir / f"{number:04d}.tsv.gz"
    with gzip.open(member, "wt", encoding="utf-8", compresslevel=3, newline="") as writer:
        rows.to_csv(writer, sep="\t", index=False, header=False, na_rep="NA", lineterminator="\n")
    return member, tuple(rows.columns), qc


def call_batch(input_dir, out_dir, pair_manifest, dna_manifest):
    roster = load_run(input_dir, pair_manifest)
    reference_dir = input_dir / "reference"
    filter_dir = input_dir / "filters"
    coding_dir = input_dir / "coding"
    contigs = pd.read_csv(reference_dir / "reference_contigs.tsv", sep="\t")
    dna_lengths = contigs.set_index("chromosome").length.to_dict()
    aliases = {}
    with (reference_dir / "hg38.chromAlias.txt").open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            names = line.split()
            known = [name for name in names if name in dna_lengths]
            canonical = known[0] if known else names[0]
            for name in names:
                if aliases.setdefault(name, canonical) != canonical:
                    raise ValueError(f"Conflicting hg38 alias {name}")
    gene_table = coding_dir / "coding_annotation_genes.tsv"
    genes = pd.read_csv(
        gene_table,
        sep="\t",
        usecols=["coding_annotation_id", "gene_id", "gene_symbol", "gene_strand"],
    )
    if genes.duplicated(["coding_annotation_id", "gene_id"]).any():
        raise ValueError("Duplicate coding-gene mapping in S0 input")
    sources = (
        DNA.load_dna_manifest(dna_manifest, set(roster.patient_id)) if DNA_FILTER_ENABLED else {}
    )
    database = gtex_positive_index(
        input_dir / "rediportal" / "TABLE1_hg38_v3.txt.gz", contigs, aliases
    )
    print(
        f"GTEx exact positive reference keys {len(database):,}. Registered pairs {len(roster):,}.",
        flush=True,
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    people = roster.to_dict(orient="records")
    worker_count = min(N_WORKERS, len(people))
    print(f"S0 calling with {worker_count} patient worker processes.", flush=True)
    output_files = ("patient_sites.tsv.gz", "coding_annotation_genes.tsv", "sample_pair_qc.tsv")
    with TemporaryDirectory(dir=out_dir, prefix=".paired_s0_") as work_dir:
        staging = Path(work_dir)
        index_path = staging / "gtex_keys.npy"
        np.save(index_path, database, allow_pickle=False)
        del database
        settings = (
            reference_dir,
            filter_dir,
            coding_dir,
            sources,
            aliases,
            dna_lengths,
            index_path,
            staging,
            DNA_FILTER_ENABLED,
        )
        patient_qc = []
        with ProcessPoolExecutor(
            max_workers=worker_count, initializer=initialize_patient_worker, initargs=settings
        ) as workers:
            for member, schema, qc in workers.map(call_and_write_patient, enumerate(people)):
                patient_qc.append((member, schema, qc))

        # RFC 1952 permits consecutive gzip members. Each patient is compressed once, by its worker.
        header = patient_qc[0][1]
        with (staging / output_files[0]).open("wb") as writer:
            writer.write(
                gzip.compress(("\t".join(header) + "\n").encode("utf-8"), compresslevel=3, mtime=0)
            )
            for member, schema, qc in patient_qc:
                if schema != header:
                    raise ValueError("Patient call schema mismatch")
                with member.open("rb") as source:
                    shutil.copyfileobj(source, writer, length=1024 * 1024)
                member.unlink()
        shutil.copyfile(gene_table, staging / output_files[1])
        pd.DataFrame(qc for _, _, qc in patient_qc).to_csv(
            staging / output_files[2], sep="\t", index=False
        )
        # Only publish the complete roster QC once the other outputs are in place.
        (out_dir / output_files[2]).unlink(missing_ok=True)
        for name in output_files:
            (staging / name).replace(out_dir / name)
    print(f"Completed {len(patient_qc)} registered RNA pairs.", flush=True)


def main():
    if not INPUT_DIR or not OUTPUT_DIR or not PAIR_MANIFEST:
        raise ValueError(
            "Set EDITING_S0_INPUT_DIR, EDITING_S0_OUTPUT_ROOT and EDITING_PAIRED_MANIFEST"
        )
    if DNA_FILTER_ENABLED and not DNA_MANIFEST:
        raise ValueError("Set EDITING_DNA_MANIFEST when EDITING_DNA_FILTER=1")
    if not 1 <= N_WORKERS <= 16:
        raise ValueError("EDITING_S0_WORKERS must be between 1 and 16")
    input_dir = Path(INPUT_DIR).resolve()
    call_batch(
        input_dir,
        Path(OUTPUT_DIR).resolve(),
        input_dir / PAIR_MANIFEST,
        input_dir / DNA_MANIFEST if DNA_MANIFEST else None,
    )


if __name__ == "__main__":
    main()
