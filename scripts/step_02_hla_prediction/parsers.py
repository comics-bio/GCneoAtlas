# Biological logic | HLA-I prediction
# Normalize the native allele spellings and require exactly one observed result per
# supported peptide–allele pair.
# Reject duplicates, unrequested pairs and invalid scores.
# Preserve an explicitly uncalibrated MHCflurry percentile as missing and check the agreement of
# PRIME and MixMHCpred binding ranks.

"""Parse the original model formats and require exact supported pair coverage."""

import re
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

# Parameters
NET_ROWS_PER_CHUNK = 50000
PRIME_BINDING_RANK_PRINT_TOLERANCE = (
    0.0005000001  # PRIME prints binding ranks to three decimal places.
)
SCORE_FIELDS = {
    "netmhcpan": {
        "Score_EL": "netmhcpan_score_el",
        "%Rank_EL": "netmhcpan_rank_el",
        "Score_BA": "netmhcpan_score_ba",
        "%Rank_BA": "netmhcpan_rank_ba",
        "Aff(nM)": "netmhcpan_affinity_nm",
        "Score_Neo": "netmhcpan_score_neo",
        "%Rank_Neo": "netmhcpan_rank_neo",
    },
    "mhcflurry": {
        "mhcflurry_affinity": "mhcflurry_affinity_nm",
        "mhcflurry_affinity_percentile": "mhcflurry_affinity_percentile",
        "mhcflurry_processing_score": "mhcflurry_processing_score",
        "mhcflurry_presentation_score": "mhcflurry_presentation_score",
        "mhcflurry_presentation_percentile": "mhcflurry_presentation_percentile",
    },
    "bigmhc_el": {"BigMHC_EL": "bigmhc_el"},
    "bigmhc_im": {"BigMHC_IM": "bigmhc_im"},
    "deephlapan": {
        "binding score": "deephlapan_binding_score",
        "immunogenic score": "deephlapan_immunogenic_score",
    },
    "prime_mix": {
        "prime_score": "prime_score",
        "prime_percent_rank": "prime_percent_rank",
        "mixmhcpred_binding_percent_rank": "mixmhcpred_binding_percent_rank",
        "mixmhcpred_score": "mixmhcpred_score",
        "mixmhcpred_native_percent_rank": "mixmhcpred_native_percent_rank",
    },
    "hlathena": {"hlathena_score": "hlathena_score", "hlathena_prank": "hlathena_prank"},
}


def parse_scores(tool, peptides, panel, work, coverage, batches):
    assert coverage.supported.isin([True, False]).all()
    peptide_positions = dict(zip(peptides.peptide_sequence, range(len(peptides))))
    allele_positions = dict(zip(panel.hla_allele, range(len(panel))))
    allele_aliases = {}
    for row in panel.itertuples(index=False):
        for spelling in [row.hla_allele, row.hla_native, row.hla_compact, "HLA-" + row.hla_compact]:
            allele_aliases[spelling] = row.hla_allele
    expected = np.zeros((len(panel), len(peptides)), dtype=bool)
    for row in coverage.itertuples(index=False):
        if row.supported:
            expected[
                allele_positions[row.hla_allele],
                peptides.peptide_length.eq(row.peptide_length).to_numpy(),
            ] = True
    seen = np.zeros_like(expected)
    scores = list(SCORE_FIELDS[tool].values())
    axis_seen = {column: np.zeros_like(expected) for column in scores}
    native_uncalibrated_alleles = set()
    if tool == "mhcflurry":
        for batch in batches:
            stderr = (batch / "stderr.log").read_text()
            native_uncalibrated_alleles.update(
                re.findall(
                    r"Allele (HLA-[ABC]\*\d+:\d+) has no percentile rank information", stderr
                )
            )
        assert native_uncalibrated_alleles <= set(panel.hla_allele)
    output_path = work / "Continuous_scores.parquet"
    writer = None
    n_parsed = 0

    def accept_frame(frame):
        """Apply the same pair and finite-value checks to each native batch or allele column."""
        nonlocal writer, n_parsed
        frame = frame.rename(columns=SCORE_FIELDS[tool]).copy()
        frame["hla_allele"] = frame.hla_allele.map(allele_aliases)
        assert frame.hla_allele.notna().all(), "Native output contains a foreign HLA allele"
        assert not frame.duplicated(["peptide_sequence", "hla_allele"]).any(), (
            "Duplicate native pair"
        )
        positions = frame.peptide_sequence.map(peptide_positions)
        assert positions.notna().all(), "Native output contains a foreign peptide"
        pidx = positions.to_numpy(dtype=int)
        aidx = frame.hla_allele.map(allele_positions).to_numpy(dtype=int)
        assert expected[aidx, pidx].all(), (
            "Native output exceeds the declared evaluable allele-length scope"
        )
        assert not seen[aidx, pidx].any(), "A pair was repeated across native batches"
        for column in scores:
            frame[column] = pd.to_numeric(frame[column], errors="raise").astype(float)
            finite = np.isfinite(frame[column])
            if tool == "mhcflurry" and column == "mhcflurry_affinity_percentile":
                permitted_na = (
                    frame.hla_allele.isin(native_uncalibrated_alleles) & frame[column].isna()
                )
                assert (finite | permitted_na).all(), (
                    column,
                    "Unexpected missing/non-finite native score",
                )
            else:
                assert finite.all(), (column, "Non-finite native score")
            axis_seen[column][aidx[finite], pidx[finite]] = True
            if "rank" in column or "percentile" in column:
                assert frame.loc[finite, column].between(0, 100).all(), (
                    column,
                    "Native percentile outside 0-100",
                )
        frame["peptide_length"] = frame.peptide_sequence.str.len().astype("int16")
        frame = frame[["peptide_sequence", "peptide_length", "hla_allele", *scores]]
        table = pa.Table.from_pandas(frame, preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(output_path, table.schema, compression="zstd")
        writer.write_table(table)
        seen[aidx, pidx] = True
        n_parsed += len(frame)

    try:
        for batch in batches:
            root = batch
            if tool == "netmhcpan":
                path = root / "stdout.log"
                header = None
                rows = []
                with path.open() as handle:
                    for line in handle:
                        fields = line.split()
                        if fields and fields[0] == "Pos" and "Peptide" in fields:
                            header = fields
                            assert set(SCORE_FIELDS[tool]) | {"MHC", "Peptide"} <= set(header)
                        elif fields and fields[0].isdigit():
                            assert header is not None, "NetMHCpan data precede its header"
                            positions = {
                                name: header.index(name)
                                for name in ["MHC", "Peptide", *SCORE_FIELDS[tool]]
                            }
                            assert len(fields) >= max(positions.values()) + 1, (
                                "Truncated NetMHCpan row"
                            )
                            row = {name: fields[index] for name, index in positions.items()}
                            row["peptide_sequence"] = row.pop("Peptide")
                            row["hla_allele"] = row.pop("MHC")
                            rows.append(row)
                            if len(rows) >= NET_ROWS_PER_CHUNK:
                                accept_frame(pd.DataFrame(rows))
                                rows = []
                if rows:
                    accept_frame(pd.DataFrame(rows))
            elif tool == "mhcflurry":
                path = root / "stdout.log"
                with path.open() as handle:
                    for skip, line in enumerate(handle):
                        if line.startswith("allele,peptide"):
                            break
                    else:
                        raise ValueError("MHCflurry native CSV header missing")
                for frame in pd.read_csv(path, skiprows=skip, chunksize=NET_ROWS_PER_CHUNK):
                    accept_frame(
                        frame.rename(
                            columns={"allele": "hla_allele", "peptide": "peptide_sequence"}
                        )
                    )
            elif tool.startswith("bigmhc"):
                path = root / "predictions.csv"
                for frame in pd.read_csv(path, chunksize=NET_ROWS_PER_CHUNK):
                    assert frame["len"].eq(frame.pep.str.len()).all()
                    accept_frame(
                        frame.rename(columns={"mhc": "hla_allele", "pep": "peptide_sequence"})
                    )
            elif tool == "deephlapan":
                path = root / "input_predicted_result.csv"
                for frame in pd.read_csv(path, chunksize=NET_ROWS_PER_CHUNK):
                    accept_frame(
                        frame.rename(columns={"HLA": "hla_allele", "Peptide": "peptide_sequence"})
                    )
            elif tool == "prime_mix":
                path = root / "predictions.txt"
                raw = pd.read_csv(path, sep=r"\s+", comment="#")
                assert raw.Peptide.is_unique
                mix_files = list(root.glob("MixMHCpred_*.txt"))
                assert len(mix_files) == 1, (
                    "Expected the captured original MixMHCpred dependency output"
                )
                mix = pd.read_csv(mix_files[0], sep="\t", comment="#")
                assert mix.Peptide.is_unique and set(mix.Peptide) == set(raw.Peptide)
                mix = mix.set_index("Peptide")

                for row in panel.itertuples(index=False):
                    if row.hla_allele not in set(coverage.loc[coverage.supported, "hla_allele"]):
                        continue
                    frame = raw[
                        [
                            "Peptide",
                            "Score_" + row.hla_compact,
                            "%Rank_" + row.hla_compact,
                            "%RankBinding_" + row.hla_compact,
                        ]
                    ].copy()
                    frame.columns = [
                        "peptide_sequence",
                        "prime_score",
                        "prime_percent_rank",
                        "mixmhcpred_binding_percent_rank",
                    ]
                    frame["hla_allele"] = row.hla_allele
                    frame["mixmhcpred_score"] = frame.peptide_sequence.map(
                        mix["Score_" + row.hla_compact]
                    )
                    frame["mixmhcpred_native_percent_rank"] = frame.peptide_sequence.map(
                        mix["%Rank_" + row.hla_compact]
                    )
                    assert np.isclose(
                        frame.mixmhcpred_binding_percent_rank,
                        frame.mixmhcpred_native_percent_rank,
                        rtol=0,
                        atol=PRIME_BINDING_RANK_PRINT_TOLERANCE,
                    ).all()
                    accept_frame(frame)
            else:
                path = root / "population/population-predictions.txt"
                with path.open() as handle:
                    first_line = handle.readline()
                raw = pd.read_csv(path, sep="\t" if "\t" in first_line else ",")
                assert raw.pep.is_unique
                for row in panel.itertuples(index=False):
                    if row.hla_allele not in set(coverage.loc[coverage.supported, "hla_allele"]):
                        continue
                    frame = raw[
                        ["pep", "MSi_" + row.hla_compact, "prank.MSi_" + row.hla_compact]
                    ].copy()
                    frame.columns = ["peptide_sequence", "hlathena_score", "hlathena_prank"]
                    frame["hla_allele"] = row.hla_allele
                    accept_frame(frame)

    finally:
        if writer is not None:
            writer.close()

    assert n_parsed > 0 and np.array_equal(seen, expected), (
        "Incomplete native prediction grid",
        int((expected & ~seen).sum()),
    )
    coverage["n_predicted_peptides"] = [
        int(
            seen[
                allele_positions[r.hla_allele],
                peptides.peptide_length.eq(r.peptide_length).to_numpy(),
            ].sum()
        )
        for r in coverage.itertuples(index=False)
    ]
    coverage["prediction_status"] = np.where(coverage.supported, "predicted", "resource_missing")
    coverage["n_missing_peptides"] = coverage.n_requested_peptides - coverage.n_predicted_peptides
    coverage.to_csv(work / "Prediction_coverage.tsv", sep="\t", index=False)
    axis_rows = []
    for row in coverage.itertuples(index=False):
        selection = peptides.peptide_length.eq(row.peptide_length).to_numpy()
        for column in scores:
            n_available = int(axis_seen[column][allele_positions[row.hla_allele], selection].sum())
            missing_reason = ""
            if not row.supported:
                missing_reason = row.missing_reason
            elif n_available < row.n_requested_peptides:
                assert (
                    tool == "mhcflurry"
                    and column == "mhcflurry_affinity_percentile"
                    and row.hla_allele in native_uncalibrated_alleles
                )
                missing_reason = "native_percentile_calibration_absent"
            axis_rows.append(
                dict(
                    tool=tool,
                    hla_allele=row.hla_allele,
                    peptide_length=row.peptide_length,
                    score=column,
                    n_requested=row.n_requested_peptides,
                    n_available=n_available,
                    n_missing=row.n_requested_peptides - n_available,
                    missing_reason=missing_reason,
                )
            )
    pd.DataFrame(axis_rows).to_csv(work / "Score_coverage.tsv", sep="\t", index=False)

    return pd.read_parquet(output_path, use_threads=False)
