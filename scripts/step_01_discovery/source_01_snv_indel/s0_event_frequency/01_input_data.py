# Biological logic | SNVs and indels | S0 Event frequency
# Admit a hotspot group when both resources have at least one carrier and either
# resource reaches 1% recurrence.
# Equality at 1% counts.
# Record recurrence in both resources separately and retain each constituent protein annotation
# for sequence reconstruction.

"""Select recurrent groups supported by COSMIC and cBioPortal before HLA annotation."""

from pathlib import Path
import pandas as pd

# Parameters
MIN_FREQUENCY = 0.01


def select_groups(groups, annotations):
    """Evaluate recurrence within each resource and keep the protein label-to-group relation."""
    rename = {
        f"{metric}_{source}": f"{metric}_discovery_{source}"
        for metric in ["n_positive", "n_evaluable", "frequency"]
        for source in ["cosmic", "cbioportal"]
    }
    groups = groups.rename(columns=rename)
    annotations = annotations.rename(columns=rename)
    for frame in [groups, annotations]:
        for source in ("cosmic", "cbioportal"):
            positive = frame[f"n_positive_discovery_{source}"]
            denominator = frame[f"n_evaluable_discovery_{source}"]
            fraction = frame[f"frequency_discovery_{source}"]
            counts_ok = (
                denominator.gt(0)
                & denominator.mod(1).eq(0)
                & positive.mod(1).eq(0)
                & positive.between(0, denominator)
            )
            if not counts_ok.fillna(False).all():
                raise ValueError(f"Invalid patient counts for {source}")
            ratio = positive / denominator
            # Do not let rounding in an input column change inclusion at the 1% boundary.
            matches = (fraction - ratio).abs().le(1e-15) & fraction.ge(MIN_FREQUENCY).eq(
                ratio.ge(MIN_FREQUENCY)
            )
            if not matches.fillna(False).all():
                raise ValueError(f"Inconsistent patient frequency for {source}")
        frame["either_ge1pct"] = frame.frequency_discovery_cosmic.ge(
            MIN_FREQUENCY
        ) | frame.frequency_discovery_cbioportal.ge(MIN_FREQUENCY)
        frame["both_detected"] = frame.n_positive_discovery_cosmic.gt(
            0
        ) & frame.n_positive_discovery_cbioportal.gt(0)
        frame["both_ge1pct"] = frame.frequency_discovery_cosmic.ge(
            MIN_FREQUENCY
        ) & frame.frequency_discovery_cbioportal.ge(MIN_FREQUENCY)
        frame["discovery_support"] = "both"
        frame.loc[~frame.frequency_discovery_cosmic.ge(MIN_FREQUENCY), "discovery_support"] = (
            "cBioPortal"
        )
        frame.loc[~frame.frequency_discovery_cbioportal.ge(MIN_FREQUENCY), "discovery_support"] = (
            "COSMIC"
        )
        frame["mutation_type"] = "missense"
        frame.loc[frame.protein_change.str.contains("fs", regex=False), "mutation_type"] = (
            "frameshift"
        )
        frame.loc[
            frame.protein_change.str.contains("del|ins|dup")
            & ~frame.protein_change.str.contains("fs"),
            "mutation_type",
        ] = "in_frame_indel"
        assert frame.either_ge1pct.all()
    selected = groups[groups.both_detected & groups.either_ge1pct]
    assert selected.identity_group_id.is_unique
    assert set(annotations.identity_group_id) == set(groups.identity_group_id)

    return groups, annotations, selected


def prepare_inputs(root: Path, output: Path):
    groups = pd.read_csv(root / "07_cross_resource_hotspot_groups.tsv", sep="\t")
    annotations = pd.read_csv(root / "06_cross_resource_annotation_frequencies.tsv", sep="\t")
    groups, annotations, selected = select_groups(groups, annotations)
    output.mkdir(parents=True, exist_ok=True)
    groups.to_csv(output / "hotspot_groups.tsv", sep="\t", index=False)
    annotations.to_csv(output / "protein_annotation_frequencies.tsv", sep="\t", index=False)
    annotations[["event_id", "identity_group_id", "identity_rule"]].to_csv(
        output / "group_annotation_map.tsv", sep="\t", index=False
    )

    print(
        f"{len(selected)} of {len(groups)} mutation groups pass the dual-resource gate", flush=True
    )
