# Biological logic | RNA editing | S0 Paired RNA calls
# Query the same patient's DNA for the exact genomic REF and ALT, matching allele-specific depth
# to the correct ALT index.
# Any measured target depth >0 in either tissue excludes that patient–site.
# Preserve measured zero, unmeasured depth and no record separately.

"""Measure the exact RNA target allele in the same patient's optional DNA evidence."""

from collections import defaultdict
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd


ROLES = ("normal", "tumor")
SOURCE_TYPES = {"vcf", "pileup", "archived_records"}
MANIFEST_COLUMNS = ["patient_id", "role", "sample_id", "source_type", "path"]
BASES = list("ACGT")
COORDINATE = ["chromosome", "position_1based"]
QUERY_WINDOW = 1_000_000
OBSERVATION = ["target_index", "role", "target_ad", "has_reads"]


class Source(NamedTuple):
    patient_id: str
    role: str
    sample_id: str
    source_type: str
    path: Path


def load_dna_manifest(path, cohort_patient_ids):
    """Validate explicit file and tissue assignments for a DNA-enabled cohort."""
    path = Path(path).resolve()
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if set(MANIFEST_COLUMNS) - set(table.columns):
        raise ValueError(f"DNA manifest requires {MANIFEST_COLUMNS}: {path}")
    table = table[MANIFEST_COLUMNS].apply(lambda col: col.str.strip())
    if table.empty or table.eq("").any().any():
        raise ValueError(f"Empty DNA source or field in {path}")
    if not table.role.isin(ROLES).all() or not table.source_type.isin(SOURCE_TYPES).all():
        raise ValueError(f"DNA manifest roles or source types are invalid: {path}")
    patients = set(cohort_patient_ids)
    expected = {(patient, role) for patient in patients for role in ROLES}
    observed = set(zip(table.patient_id, table.role))
    if expected != observed:
        raise ValueError(
            f"DNA manifest tissue assignments differ from RNA roster: missing={sorted(expected - observed)}, "
            f"extra={sorted(observed - expected)}"
        )
    if table.groupby(["patient_id", "role"]).sample_id.nunique().gt(1).any():
        raise ValueError("Each patient's DNA tissue must use one registered sample ID")
    assignments = table[["sample_id", "patient_id", "role"]].drop_duplicates()
    if not assignments.sample_id.is_unique:
        raise ValueError("A DNA sample ID is registered to multiple patients or tissue roles")

    result = defaultdict(list)
    seen = set()
    for patient, role, sample, source_type, raw_path in table.itertuples(index=False, name=None):
        source_path = (path.parent / Path(raw_path).expanduser()).resolve()
        if not source_path.is_file():
            raise FileNotFoundError(f"Missing declared DNA source: {source_path}")
        if source_type == "vcf" and not any(
            Path(str(source_path) + ext).is_file() for ext in (".tbi", ".csi")
        ):
            raise FileNotFoundError(f"Missing DNA VCF index: {source_path}")
        key = patient, role, source_path
        if key in seen:
            raise ValueError(f"Duplicate DNA source assignment: {key}")
        seen.add(key)
        result[patient].append(Source(patient, role, sample, source_type, source_path))
    return {patient: tuple(sources) for patient, sources in result.items()}


def read_indexed_vcf(path, sources, targets, aliases, ref_lengths):
    """Query occupied reference windows and resolve FORMAT/AD in REF/ALT order."""
    import pysam

    observations = []
    with pysam.VariantFile(str(path)) as vcf:
        if "AD" not in vcf.header.formats or vcf.header.formats["AD"].number != "R":
            raise ValueError(f"DNA VCF requires FORMAT/AD Number=R: {path}")
        if any(source.sample_id not in vcf.header.samples for source in sources):
            raise ValueError(f"DNA VCF sample disagrees with manifest: {path}")
        contigs = {}
        for native in vcf.header.contigs:
            canon = aliases.get(native, native)
            if canon in contigs:
                raise ValueError(
                    f"Duplicate equivalent VCF contigs in {path}: {native}, {contigs[canon]}"
                )
            contigs[canon] = native
        for chromosome, subset in targets.groupby("chromosome", sort=False):
            native = contigs.get(chromosome)
            if native is None:
                continue
            length = vcf.header.contigs[native].length
            if length is not None and length != ref_lengths[chromosome]:
                raise ValueError(f"GRCh38 VCF contig length mismatch: {path} {native}")
            for _, block in subset.groupby(
                (subset.position_1based - 1) // QUERY_WINDOW, sort=False
            ):
                loci = defaultdict(list)
                for position, ref, alt, index in block[
                    ["position_1based", "genome_ref", "genomic_product", "target_index"]
                ].itertuples(index=False, name=None):
                    loci[position].append((ref, alt, index))
                for rec in vcf.fetch(native, min(loci) - 1, max(loci)):
                    if rec.pos not in loci:
                        continue
                    alleles = tuple(value.upper() for value in rec.alleles)
                    if any(alleles[0][0] != ref for ref, _, _ in loci[rec.pos]):
                        raise ValueError(
                            f"GRCh38 DNA reference mismatch: {path} {native}:{rec.pos}"
                        )
                    for source in sources:
                        sample = rec.samples[source.sample_id]
                        ad = tuple(sample.get("AD") or ())
                        if ad == (None,):
                            ad = ()
                        if ad and (
                            len(ad) != len(alleles)
                            or any(value is not None and value < 0 for value in ad)
                        ):
                            raise ValueError(
                                f"Invalid allele depth vector: {path} {native}:{rec.pos}"
                            )
                        depths = {
                            allele: value
                            for allele, value in zip(alleles, ad)
                            if allele in BASES and value is not None and len(alleles[0]) == 1
                        }
                        dp = sample.get("DP")
                        has_reads = (
                            dp > 0
                            if dp is not None
                            else any(value > 0 for value in depths.values())
                        )
                        for _, alt, index in loci[rec.pos]:
                            observations.append((index, source.role, depths.get(alt), has_reads))
    return pd.DataFrame.from_records(observations, columns=OBSERVATION)


def match_records(records, targets, aliases):
    records["chromosome"] = records.chromosome.map(lambda value: aliases.get(value, value))
    return targets.merge(records, on=COORDINATE, how="inner", validate="many_to_many")


def read_archived_records(path, sources, targets, aliases):
    """Read original DNA records saved for an earlier targeted review."""
    fields = [
        *COORDINATE,
        "record_ref",
        "record_alts",
        "role",
        "sample",
        "source",
        "AD",
        "DP",
        *BASES,
        "other_ALT_reads",
    ]
    records = pd.read_csv(
        path,
        sep="\t",
        usecols=fields,
        dtype={
            "chromosome": str,
            "record_ref": str,
            "record_alts": str,
            "sample": str,
            "AD": str,
            "role": str,
        },
    )
    if not records.role.isin(ROLES).all():
        raise ValueError(f"Unknown DNA record tissue: {path}")
    role_samples = {source.role: source.sample_id for source in sources}
    records = records.loc[records.role.isin(role_samples)].copy()
    if not records["sample"].eq(records.role.map(role_samples)).all():
        raise ValueError(f"Archived DNA sample disagrees with manifest: {path}")
    matched = match_records(records, targets, aliases)
    if matched.empty:
        return pd.DataFrame(columns=OBSERVATION)
    if not matched.record_ref.str[0].eq(matched.genome_ref).all():
        raise ValueError(f"Archived DNA REF differs from GRCh38: {path}")

    matched["target_ad"] = np.nan
    for (ref, alts, product), rows in matched.groupby(
        ["record_ref", matched.record_alts.fillna(""), "genomic_product"],
        sort=False,
    ).groups.items():
        group = matched.loc[rows]
        if len(ref) != 1:
            continue
        alleles = [ref, *(alts.split(",") if alts not in {"", "."} else [])]
        counts = group.AD.fillna(".").str.split(",")
        has_ad = group.AD.notna() & group.AD.ne(".")
        if not counts.loc[has_ad].str.len().eq(len(alleles)).all():
            raise ValueError(f"Archived AD order disagrees with REF/ALT: {path}")
        if product in alleles:
            raw_count = counts.str[alleles.index(product)].replace(".", np.nan)
            matched.loc[rows, "target_ad"] = pd.to_numeric(raw_count, errors="raise")
        else:
            # A pileup's aggregated other-alt count resolves an unlisted base only when it is zero.
            zero = group.source.eq("GetPileupSummaries") & group.other_ALT_reads.eq(0)
            matched.loc[group.index[zero], "target_ad"] = 0
        recorded = pd.to_numeric(group[product], errors="raise")
        observed = matched.loc[rows, "target_ad"]
        if observed.lt(0).any() or not np.allclose(observed, recorded, equal_nan=True):
            raise ValueError(
                f"Archived target count disagrees with original DNA allele depth: {path}"
            )
    matched["has_reads"] = matched.DP.gt(0) | (matched.DP.isna() & matched[BASES].sum(axis=1).gt(0))
    return matched[OBSERVATION]


def read_panel_pileup(path, sources, targets, aliases):
    records = pd.read_csv(path, sep="\t", dtype={"chromosome": str, "sample_id": str})
    if not records.sample_role.isin(ROLES).all():
        raise ValueError(f"Unknown panel DNA tissue: {path}")
    role_samples = {source.role: source.sample_id for source in sources}
    records = records.loc[records.sample_role.isin(role_samples)].rename(
        columns={
            "genome_ref": "panel_ref",
            "sample_role": "role",
        }
    )
    if (
        not records.patient_id.eq(sources[0].patient_id).all()
        or not records.sample_id.eq(records.role.map(role_samples)).all()
    ):
        raise ValueError(f"Panel DNA sample disagrees with manifest: {path}")
    counts = records[["ref_count", "alt_count", "other_alt_count"]]
    if (
        counts.isna().any().any()
        or counts.lt(0).any().any()
        or not counts.sum(axis=1).eq(records.total_depth).all()
    ):
        raise ValueError(f"Invalid panel DNA allele counts: {path}")
    matched = match_records(records, targets, aliases)
    if (
        not matched.panel_ref.eq(matched.genome_ref).all()
        or not matched.panel_alt.isin(BASES).all()
    ):
        raise ValueError(f"Panel DNA reference or alternate disagrees with GRCh38: {path}")
    matched["target_ad"] = matched.alt_count.where(
        matched.genomic_product.eq(matched.panel_alt),
        0.0,
    ).where(matched.genomic_product.eq(matched.panel_alt) | matched.other_alt_count.eq(0))
    matched["has_reads"] = matched.total_depth.gt(0)
    return matched[OBSERVATION]


def review_dna(events, sources, aliases, ref_lengths, enabled=True):
    """Return nullable target AD and separate evidence status for each declared DNA tissue."""
    result = pd.DataFrame(index=np.arange(len(events)))
    for role in ROLES:
        result[f"{role}_DNA_target_AD"] = pd.array([pd.NA] * len(events), dtype="Int64")
        result[f"{role}_DNA_status"] = "no_locus_record" if enabled else "not_requested"
    result["exclude_personal_DNA_product"] = False
    if enabled and {source.role for source in sources} != set(ROLES):
        raise ValueError("DNA-enabled patient must have declared tumor and normal sources")
    if not enabled or events.empty:
        result.index = events.index
        return result

    fields = [*COORDINATE, "genome_ref", "genomic_substrate", "genomic_product"]
    targets = events[fields].copy()
    if (
        not targets.genome_ref.eq(targets.genomic_substrate).all()
        or not (
            targets.genome_ref.isin(BASES)
            & targets.genomic_product.isin(BASES)
            & targets.genome_ref.ne(targets.genomic_product)
        ).all()
    ):
        raise ValueError(
            "DNA screening requires a genomic-forward single-base target with its GRCh38 REF"
        )
    targets["chromosome"] = targets.chromosome.map(lambda value: aliases.get(value, value))
    limits = targets.chromosome.map(ref_lengths)
    if not (targets.position_1based.ge(1) & targets.position_1based.le(limits)).all():
        raise ValueError("DNA review targets are outside GRCh38 reference bounds")
    targets["target_index"] = np.arange(len(targets))
    by_path = defaultdict(list)
    for source in sources:
        by_path[(source.source_type, source.path)].append(source)
    frames = []
    for (source_type, path), assigned in by_path.items():
        if source_type == "vcf":
            observed = read_indexed_vcf(path, assigned, targets, aliases, ref_lengths)
        elif source_type == "archived_records":
            observed = read_archived_records(path, assigned, targets, aliases)
        elif source_type == "pileup":
            observed = read_panel_pileup(path, assigned, targets, aliases)
        else:
            raise ValueError(f"Unsupported DNA source type: {source_type}")
        if not observed.empty:
            frames.append(observed)

    if frames:
        observations = pd.concat(frames, ignore_index=True)
        measured = observations.target_ad.gt(0) | (
            observations.target_ad.eq(0) & observations.has_reads
        )
        observations["measured_ad"] = observations.target_ad.where(measured)
        for role, rows in observations.groupby("role", sort=False):
            selected = rows.groupby("target_index").measured_ad.max()
            result.loc[selected.index, f"{role}_DNA_target_AD"] = selected.astype("Int64")
            result.loc[selected.index, f"{role}_DNA_status"] = np.select(
                [selected.gt(0), selected.eq(0)],
                ["product_reads_observed", "target_observed_zero"],
                default="record_without_measured_target",
            )
        result["exclude_personal_DNA_product"] = result.normal_DNA_target_AD.fillna(0).gt(
            0
        ) | result.tumor_DNA_target_AD.fillna(0).gt(0)
    result.index = events.index
    return result
