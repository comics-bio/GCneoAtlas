# Biological logic | HLA-I prediction
# Score each distinct 8–11mer against 114 alleles, preserving I/L.
# Use the lower NetMHCpan EL or Neo rank, MHCflurry affinity percentile, HLAthena and MixMHCpred
# ranks, and input-pool percentiles for BigMHC EL and DeepHLApan binding.
# For the latter two, use the maximum tied rank within allele and length.
# Call ranks ≤0.5% strong and ranks >0.5% through 2% weak.
# Joint support requires at least one such rank and, for that same pair, PRIME rank ≤2%, BigMHC
# IM >0.5 or DeepHLApan IM >0.5.
# Keep unavailable evidence missing.

"""Predict HLA-I scores for a peptide list with the 114 study alleles."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd

if __package__:
    from .native import run_tool
    from .parsers import SCORE_FIELDS, parse_scores
else:
    from native import run_tool
    from parsers import SCORE_FIELDS, parse_scores

# Parameters
SOFTWARE = Path("/opt/gcneo/tools")
OUTPUT = Path("predictions")
CORES = 4
ALLELES = (
    "HLA-A*01:01",
    "HLA-A*02:01",
    "HLA-A*02:03",
    "HLA-A*02:05",
    "HLA-A*02:06",
    "HLA-A*02:07",
    "HLA-A*02:10",
    "HLA-A*02:16",
    "HLA-A*03:01",
    "HLA-A*03:02",
    "HLA-A*11:01",
    "HLA-A*11:02",
    "HLA-A*24:02",
    "HLA-A*24:04",
    "HLA-A*24:07",
    "HLA-A*24:08",
    "HLA-A*24:10",
    "HLA-A*24:20",
    "HLA-A*24:28",
    "HLA-A*26:01",
    "HLA-A*26:02",
    "HLA-A*26:03",
    "HLA-A*26:05",
    "HLA-A*29:01",
    "HLA-A*29:02",
    "HLA-A*30:01",
    "HLA-A*30:04",
    "HLA-A*31:01",
    "HLA-A*32:01",
    "HLA-A*33:01",
    "HLA-A*33:03",
    "HLA-A*68:01",
    "HLA-A*69:01",
    "HLA-B*07:02",
    "HLA-B*07:05",
    "HLA-B*08:01",
    "HLA-B*13:01",
    "HLA-B*13:02",
    "HLA-B*14:01",
    "HLA-B*14:02",
    "HLA-B*15:01",
    "HLA-B*15:02",
    "HLA-B*15:07",
    "HLA-B*15:08",
    "HLA-B*15:11",
    "HLA-B*15:17",
    "HLA-B*15:18",
    "HLA-B*15:25",
    "HLA-B*15:27",
    "HLA-B*15:38",
    "HLA-B*15:46",
    "HLA-B*18:01",
    "HLA-B*18:02",
    "HLA-B*27:04",
    "HLA-B*27:05",
    "HLA-B*27:06",
    "HLA-B*35:01",
    "HLA-B*35:02",
    "HLA-B*35:03",
    "HLA-B*35:05",
    "HLA-B*35:08",
    "HLA-B*37:01",
    "HLA-B*38:01",
    "HLA-B*38:02",
    "HLA-B*39:01",
    "HLA-B*40:01",
    "HLA-B*40:02",
    "HLA-B*40:06",
    "HLA-B*41:02",
    "HLA-B*44:02",
    "HLA-B*44:03",
    "HLA-B*45:01",
    "HLA-B*46:01",
    "HLA-B*48:01",
    "HLA-B*50:01",
    "HLA-B*51:01",
    "HLA-B*51:02",
    "HLA-B*51:08",
    "HLA-B*52:01",
    "HLA-B*52:06",
    "HLA-B*54:01",
    "HLA-B*55:02",
    "HLA-B*55:07",
    "HLA-B*56:01",
    "HLA-B*56:03",
    "HLA-B*56:04",
    "HLA-B*57:01",
    "HLA-B*58:01",
    "HLA-B*59:01",
    "HLA-B*67:01",
    "HLA-C*01:02",
    "HLA-C*02:02",
    "HLA-C*03:02",
    "HLA-C*03:03",
    "HLA-C*03:04",
    "HLA-C*04:01",
    "HLA-C*04:03",
    "HLA-C*05:01",
    "HLA-C*06:02",
    "HLA-C*07:01",
    "HLA-C*07:02",
    "HLA-C*07:04",
    "HLA-C*07:67",
    "HLA-C*08:01",
    "HLA-C*08:02",
    "HLA-C*08:03",
    "HLA-C*12:02",
    "HLA-C*12:03",
    "HLA-C*14:02",
    "HLA-C*14:03",
    "HLA-C*15:02",
    "HLA-C*15:05",
    "HLA-C*16:02",
    "HLA-C*17:01",
)
STRONG_PERCENTILE = 0.5
WEAK_PERCENTILE = 2.0
PRIME_IM_PERCENTILE = 2.0
IM_SCORE_THRESHOLD = 0.5
POOL_RANK_METHOD = "max"

KEY = ["peptide_sequence", "hla_allele"]


def prepare_peptides(sequences):
    """Accept one sequence per line or an iterable. Exact amino acid identity includes I/L."""
    if isinstance(sequences, str):
        sequences = sequences.splitlines()
    values = pd.Series(list(sequences), dtype=object)
    if values.empty or not values.map(lambda value: isinstance(value, str)).all():
        raise ValueError("Provide one nonempty peptide sequence per line")
    values = values.str.strip()
    invalid = ~values.str.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]{8,11}")
    if invalid.any():
        raise ValueError(f"Expected 8–11 uppercase amino acids at line {int(invalid.idxmax()) + 1}")
    peptides = (
        values.drop_duplicates().sort_values().reset_index(drop=True).to_frame("peptide_sequence")
    )
    peptides["peptide_length"] = peptides.peptide_sequence.str.len()
    return peptides


def hla_panel():
    native = [a.replace("*", "") for a in ALLELES]
    return pd.DataFrame(
        {
            "hla_allele": ALLELES,
            "hla_native": native,
            "hla_compact": [a[4:].replace(":", "") for a in native],
        }
    )


def label_scores(scores):
    """The percentile denominator is the current input pool within each allele and length."""
    if scores.duplicated(KEY).any():
        raise ValueError("Duplicate peptide and allele combination")
    grouped = scores.groupby(["hla_allele", "peptide_length"], observed=True, sort=True)
    labels = scores[["peptide_sequence", "peptide_length", "hla_allele"]].copy()
    labels["n_peptides_in_input_pool"] = grouped.peptide_sequence.transform("size")
    labels["netmhcpan_label_rank"] = np.minimum(scores.netmhcpan_rank_el, scores.netmhcpan_rank_neo)
    labels["mhcflurry_label_rank"] = scores.mhcflurry_affinity_percentile
    labels["hlathena_label_rank"] = scores.hlathena_prank
    labels["mixmhcpred_label_rank"] = scores.mixmhcpred_binding_percent_rank
    for tool, score in [
        ("bigmhc_el", "bigmhc_el"),
        ("deephlapan_binding", "deephlapan_binding_score"),
    ]:
        rank = grouped[score].rank(method=POOL_RANK_METHOD, ascending=False)
        labels[tool + "_pool_rank_max"] = rank
        labels[tool + "_label_rank"] = 100 * rank / labels.n_peptides_in_input_pool
    presentation_tools = [
        "netmhcpan",
        "mhcflurry",
        "hlathena",
        "mixmhcpred",
        "bigmhc_el",
        "deephlapan_binding",
    ]
    for tool in presentation_tools:
        rank = labels[tool + "_label_rank"]
        labels[tool + "_label"] = np.select(
            [rank.isna(), rank.le(STRONG_PERCENTILE), rank.le(WEAK_PERCENTILE)],
            ["not_evaluable", "strong", "weak"],
            default="below_project_support_threshold",
        )
    for name, score, threshold, inclusive in [
        ("prime_im_positive", "prime_percent_rank", PRIME_IM_PERCENTILE, True),
        ("bigmhc_im_positive", "bigmhc_im", IM_SCORE_THRESHOLD, False),
        ("deephlapan_im_positive", "deephlapan_immunogenic_score", IM_SCORE_THRESHOLD, False),
    ]:
        values = scores[score]
        positive = values.le(threshold) if inclusive else values.gt(threshold)
        labels[name] = positive.astype("boolean").mask(values.isna())
    label_columns = [tool + "_label" for tool in presentation_tools]
    labels["n_presentation_tools_evaluable"] = labels[label_columns].ne("not_evaluable").sum(axis=1)
    labels["n_presentation_tools_supporting"] = (
        labels[label_columns].isin(["strong", "weak"]).sum(axis=1)
    )
    im_columns = ["prime_im_positive", "bigmhc_im_positive", "deephlapan_im_positive"]
    labels["im_any_positive"] = (
        labels[im_columns].any(axis=1).astype("boolean").mask(labels[im_columns].isna().all(axis=1))
    )
    labels["same_pair_joint_label"] = (
        labels.n_presentation_tools_supporting.gt(0) & labels.im_any_positive
    ).astype("boolean")
    labels.loc[labels.n_presentation_tools_evaluable.eq(0), "same_pair_joint_label"] = pd.NA
    assert len(labels) == len(scores)

    return labels


def predict(peptides, *, software=SOFTWARE, output=OUTPUT, cores=CORES):
    """Run six tool families and return one record per exact peptide and HLA-I allele."""
    if not __debug__:
        raise RuntimeError("Use standard Python execution so native score checks stay active")
    sequences = prepare_peptides(peptides)
    panel = hla_panel()
    software = Path(software).resolve()
    output = Path(output).resolve()
    if not software.is_dir():
        raise FileNotFoundError(f"Install native tools under {software} or supply software=...")
    if not isinstance(cores, int) or cores < 3:
        raise ValueError("Allow at least three CPU threads for the native BigMHC workers")
    output.mkdir(parents=True, exist_ok=False)
    sequences.to_csv(output / "peptides.tsv", index=False, sep="\t")
    scores = sequences.merge(panel[["hla_allele"]], how="cross")
    for tool in SCORE_FIELDS:
        print(f"Running {tool}", file=sys.stderr, flush=True)
        work, coverage, batches = run_tool(tool, sequences, panel, output, software, cores)
        raw = parse_scores(tool, sequences, panel, work, coverage, batches)
        scores = scores.merge(raw, on=[*KEY, "peptide_length"], how="left", validate="one_to_one")
    if len(scores) != len(sequences) * len(ALLELES):
        raise ValueError("Incomplete peptide-by-allele grid")
    labels = label_scores(scores)
    result = scores.merge(labels, on=[*KEY, "peptide_length"], validate="one_to_one")
    result.to_csv(output / "peptide_hla_predictions.tsv.gz", sep="\t", index=False, na_rep="NA")
    return result


if __name__ == "__main__":
    result = predict(sys.stdin)
    print(f"{len(result)} peptide-HLA rows in {OUTPUT}/peptide_hla_predictions.tsv.gz")
