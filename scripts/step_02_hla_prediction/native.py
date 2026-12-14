# Biological logic | HLA-I prediction
# Evaluate the submitted peptide lengths against each tool's allele and calibration
# resources before execution.
# Split native calls into batches without changing the requested peptide–allele grid.
# Record unavailable routes explicitly, and retain separate BigMHC EL and IM results.

"""Native model execution for one set of exact peptide sequences."""

from pathlib import Path
import csv
import os
import shutil
import subprocess
import pandas as pd

# Parameters
SCRIPT_ROOT = Path(__file__).resolve().parent
ALLELES_PER_MEMORY_BATCH = 8
NETMHCPAN_ALLELES_PER_BATCH = 48
BIGMHC_BATCH_SIZE = 512
SINGULARITY = "singularity"
# The study panel has four HLAthena length-specific route lists.
SPECIFIC_MODELS = {
    8: [
        "A0202",
        "A1101",
        "A1102",
        "A3301",
        "A3303",
        "A3401",
        "A3402",
        "A3601",
        "A6601",
        "B0702",
        "B0704",
        "B0801",
        "B1302",
        "B1402",
        "B1501",
        "B1502",
        "B1503",
        "B1510",
        "B1517",
        "B1801",
        "B3503",
        "B3507",
        "B3701",
        "B3802",
        "B4001",
        "B4002",
        "B4006",
        "B4201",
        "B4601",
        "B4901",
        "B5101",
        "B5201",
        "B5301",
        "B5401",
        "B5501",
        "B5502",
        "B5601",
        "B5703",
        "B5801",
        "B5802",
        "C0102",
        "C0302",
        "C0303",
        "C0304",
        "C0401",
        "C0403",
        "C0501",
        "C0602",
        "C0701",
        "C0702",
        "C0704",
        "C0801",
        "C0802",
        "C1203",
        "C1402",
        "C1403",
        "C1502",
        "C1601",
        "C1701",
        "G0101",
        "G0104",
    ],
    9: [
        "A0101",
        "A0201",
        "A0202",
        "A0203",
        "A0204",
        "A0205",
        "A0206",
        "A0207",
        "A0211",
        "A0301",
        "A1101",
        "A1102",
        "A2301",
        "A2402",
        "A2407",
        "A2501",
        "A2601",
        "A2902",
        "A3001",
        "A3002",
        "A3101",
        "A3201",
        "A3301",
        "A3303",
        "A3401",
        "A3402",
        "A3601",
        "A6601",
        "A6801",
        "A6802",
        "A7401",
        "B0702",
        "B0704",
        "B0801",
        "B1301",
        "B1302",
        "B1402",
        "B1501",
        "B1502",
        "B1503",
        "B1510",
        "B1517",
        "B1801",
        "B2705",
        "B3501",
        "B3503",
        "B3507",
        "B3701",
        "B3801",
        "B3802",
        "B4001",
        "B4002",
        "B4006",
        "B4201",
        "B4402",
        "B4403",
        "B4501",
        "B4601",
        "B4901",
        "B5001",
        "B5101",
        "B5201",
        "B5301",
        "B5401",
        "B5501",
        "B5502",
        "B5601",
        "B5701",
        "B5703",
        "B5801",
        "B5802",
        "C0102",
        "C0202",
        "C0302",
        "C0303",
        "C0304",
        "C0401",
        "C0403",
        "C0501",
        "C0602",
        "C0701",
        "C0702",
        "C0704",
        "C0801",
        "C0802",
        "C1202",
        "C1203",
        "C1402",
        "C1403",
        "C1502",
        "C1601",
        "C1701",
        "G0101",
        "G0103",
        "G0104",
    ],
    10: [
        "A0101",
        "A0201",
        "A0202",
        "A0203",
        "A0204",
        "A0205",
        "A0206",
        "A0207",
        "A0211",
        "A0301",
        "A1101",
        "A1102",
        "A2301",
        "A2402",
        "A2407",
        "A2501",
        "A2601",
        "A2902",
        "A3001",
        "A3002",
        "A3101",
        "A3201",
        "A3301",
        "A3303",
        "A3401",
        "A3402",
        "A3601",
        "A6601",
        "A6801",
        "A6802",
        "A7401",
        "B0702",
        "B0704",
        "B1301",
        "B1302",
        "B1402",
        "B1501",
        "B1502",
        "B1503",
        "B1510",
        "B1517",
        "B1801",
        "B2705",
        "B3501",
        "B3503",
        "B3507",
        "B3701",
        "B3801",
        "B3802",
        "B4001",
        "B4002",
        "B4006",
        "B4201",
        "B4402",
        "B4403",
        "B4501",
        "B4601",
        "B4901",
        "B5001",
        "B5101",
        "B5301",
        "B5401",
        "B5501",
        "B5502",
        "B5601",
        "B5701",
        "B5703",
        "B5801",
        "B5802",
        "C0102",
        "C0202",
        "C0302",
        "C0303",
        "C0304",
        "C0401",
        "C0403",
        "C0501",
        "C0602",
        "C0701",
        "C0702",
        "C0801",
        "C0802",
        "C1202",
        "C1203",
        "C1402",
        "C1403",
        "C1502",
        "C1601",
        "G0101",
        "G0104",
    ],
    11: [
        "A0101",
        "A0201",
        "A0202",
        "A0203",
        "A0204",
        "A0205",
        "A0206",
        "A0207",
        "A0211",
        "A0301",
        "A1101",
        "A1102",
        "A2301",
        "A2402",
        "A2407",
        "A2501",
        "A2601",
        "A2902",
        "A3001",
        "A3002",
        "A3101",
        "A3201",
        "A3301",
        "A3303",
        "A3401",
        "A3402",
        "A3601",
        "A6601",
        "A6801",
        "A6802",
        "A7401",
        "B0702",
        "B0704",
        "B1301",
        "B1302",
        "B1501",
        "B1503",
        "B1517",
        "B2705",
        "B3501",
        "B3503",
        "B3507",
        "B3801",
        "B3802",
        "B4001",
        "B4002",
        "B4006",
        "B4201",
        "B4402",
        "B4403",
        "B4501",
        "B4901",
        "B5001",
        "B5301",
        "B5401",
        "B5501",
        "B5502",
        "B5601",
        "B5701",
        "B5703",
        "B5801",
        "B5802",
        "C0202",
        "C0303",
        "C0304",
        "C0401",
        "C0801",
        "C0802",
        "C1202",
        "C1203",
        "C1402",
        "C1403",
        "C1502",
        "C1601",
    ],
}
UNLISTED_ROUTES = {
    8: ["A0216", "A2428", "B5507"],
    9: ["A0216", "A2428", "B5507"],
    10: ["A0216", "A2428", "B5507"],
    11: ["A0216", "A2428", "B5507"],
}


def run_tool(tool, peptides, panel, task, software, cores):
    """Run the native command for each batch and retain its output for parsing."""
    work = task / "raw" / tool
    work.mkdir(parents=True, exist_ok=False)
    lengths = sorted(peptides.peptide_length.unique().tolist())
    requested = panel[["hla_allele", "hla_native", "hla_compact"]].merge(
        pd.DataFrame({"peptide_length": lengths}), how="cross"
    )
    requested["supported"] = False
    requested["resource_route"] = ""
    requested["missing_reason"] = ""

    # Native allele and calibration resources determine availability, not prior positive labels.
    if tool == "netmhcpan":
        supported = {
            line.split()[0]
            for line in (software / "netMHCpan-4.2c/data/MHC_pseudo.dat").read_text().splitlines()
            if line.strip()
        }
        requested["supported"] = requested.hla_native.isin(supported)
        requested["resource_route"] = "native_pseudosequence"
    elif tool == "mhcflurry":
        root = software / "mhcflurry_models/affinity_predictor"
        sequences = (
            pd.read_csv(root / "allele_sequences.csv").set_index("allele").sequence.to_dict()
        )
        with (root / "percent_ranks.csv").open() as handle:
            calibrated = next(csv.reader(handle))[1:]
        calibrated_sequences = {sequences[a] for a in calibrated if a in sequences}
        requested["supported"] = requested.hla_allele.map(sequences).isin(calibrated_sequences)
        requested["resource_route"] = "native_sequence_and_calibration"
    elif tool.startswith("bigmhc"):
        supported = set(pd.read_csv(software / "bigmhc-v1.0/data/pseudoseqs.csv").mhc)
        requested["supported"] = requested.hla_allele.isin(supported)
        requested["resource_route"] = "native_pseudosequence"
    elif tool == "deephlapan":
        supported = {
            line.split()[0]
            for line in (software / "deephlapan-v1.1.1/deephlapan/model/MHC_pseudo.dat")
            .read_text()
            .splitlines()
            if line.strip()
        }
        requested["supported"] = requested.hla_native.isin(supported)
        requested["resource_route"] = "native_pseudosequence"
    elif tool == "prime_mix":
        prime_alleles = set((software / "PRIME-2.1/lib/alleles.txt").read_text().split())
        direct = set(pd.read_csv(software / "MixMHCpred-3.0/lib/alleles_list.txt", sep="\t").Allele)
        pan = set(
            pd.read_csv(software / "MixMHCpred-3.0/lib/MHC_I_sequences.txt", sep=r"\s+").Allele
        )
        requested["supported"] = requested.hla_compact.isin(prime_alleles & (direct | pan))
        requested["resource_route"] = requested.hla_compact.map(
            lambda a: "native_specific_motifs" if a in direct else "native_pan_allele_model"
        )
    else:
        models = software / "hlathena/models"
        statuses, route_names, reasons = [], [], []
        for row in requested.itertuples(index=False):
            specific = row.hla_compact in SPECIFIC_MODELS[row.peptide_length]
            if specific:
                paths = [
                    models / row.hla_compact,
                    models
                    / f"models_linear/models_linear_{row.peptide_length}_{row.hla_compact}_slim.RDS",
                    models / f"ecdf/ecdf_panpan_{row.hla_compact}_nmhc_mhcflurry.RDS",
                ]
            else:
                paths = [
                    models / "models_panpan/models_pan_pan_CV",
                    models
                    / f"models_panpan/models_linear_pan_pan/models_linear_{row.peptide_length}_{row.hla_compact[0]}_slim.RDS",
                    models / f"models_panpan/ecdf/ecdf_panpan_{row.hla_compact}.RDS",
                ]
            absent = [str(path.relative_to(models)) for path in paths if not path.exists()]
            official_route_exists = row.hla_compact not in UNLISTED_ROUTES[row.peptide_length]
            if official_route_exists:
                assert not absent, (
                    row.hla_allele,
                    row.peptide_length,
                    "Available official resources not fully installed",
                    absent,
                )
            statuses.append(not absent)
            route_names.append("specific" if specific else "pan")
            reasons.append(";".join(absent))
        requested["supported"] = statuses
        requested["resource_route"] = route_names
        requested["missing_reason"] = reasons
    requested.loc[~requested.supported & requested.missing_reason.eq(""), "missing_reason"] = (
        "native_allele_or_calibration_unavailable"
    )
    length_counts = peptides.groupby("peptide_length").size()
    requested["n_requested_peptides"] = requested.peptide_length.map(length_counts)
    requested.to_csv(work / "requested_coverage.tsv", sep="\t", index=False)
    supported_rows = requested.loc[requested.supported].copy()
    if supported_rows.empty:
        raise ValueError(f"No supported allele-length combinations for {tool}")

    # Runtime controls change concurrency only; the native scores and ensemble are unchanged.
    threads = min(4, cores)
    if tool.startswith("bigmhc"):
        threads = min(
            4, max(1, cores - 2)
        )  # Reserve CPU capacity for the two native data-loader workers.
    environment = os.environ.copy()
    environment.pop(
        "PYTHONPATH", None
    )  # Keep analysis-only packages out of native model environments.
    environment.update(
        OMP_NUM_THREADS=str(threads),
        OPENBLAS_NUM_THREADS=str(threads),
        MKL_NUM_THREADS=str(threads),
        NUMEXPR_NUM_THREADS=str(threads),
        TF_NUM_INTRAOP_THREADS=str(threads),
        TF_NUM_INTEROP_THREADS="1",
        CUDA_VISIBLE_DEVICES="",
        PYTHONUNBUFFERED="1",
    )
    native_batches = []
    all_alleles = supported_rows.hla_allele.drop_duplicates().tolist()
    batch_width = (
        ALLELES_PER_MEMORY_BATCH
        if tool in {"bigmhc_el", "bigmhc_im", "deephlapan"}
        else len(all_alleles)
    )
    if tool == "netmhcpan":
        batch_width = NETMHCPAN_ALLELES_PER_BATCH
    for offset in range(0, len(all_alleles), batch_width):
        selected = all_alleles[offset : offset + batch_width]
        batch = work / f"batch_{offset // batch_width + 1:03d}"
        batch.mkdir()
        available = supported_rows.loc[supported_rows.hla_allele.isin(selected)]
        pairs = peptides[["peptide_sequence", "peptide_length"]].merge(
            available[["hla_allele", "hla_native", "hla_compact", "peptide_length"]],
            on="peptide_length",
            validate="many_to_many",
        )
        assert not pairs.duplicated(["peptide_sequence", "hla_allele"]).any()
        sequence_file = batch / "peptides.txt"
        sequence_file.write_text("\n".join(sorted(pairs.peptide_sequence.unique())) + "\n")
        compact = ",".join(sorted(pairs.hla_compact.unique()))
        native = ",".join(sorted(pairs.hla_native.unique()))
        cwd = batch
        env = environment.copy()
        if tool == "netmhcpan":
            env["TMPDIR"] = str(task / "tmp/netmhcpan" / batch.name)
            Path(env["TMPDIR"]).mkdir(parents=True)
            command = [
                str(software / "netMHCpan-4.2c/netMHCpan"),
                "-p",
                "-f",
                sequence_file.name,
                "-a",
                native,
                "-BA",
                "-neo",
            ]
        elif tool == "mhcflurry":
            input_file = batch / "input.csv"
            pairs[["hla_allele", "peptide_sequence"]].rename(
                columns={"hla_allele": "allele", "peptide_sequence": "peptide"}
            ).to_csv(input_file, index=False)
            command = [
                str(software / "envs/mhcflurry_2_2_1/bin/mhcflurry-predict"),
                "--models",
                str(software / "mhcflurry_models"),
                "--no-flanking",
                str(input_file),
            ]
        elif tool == "prime_mix":
            env["PATH"] = str(software / "envs/prime_2_1/bin") + os.pathsep + env["PATH"]
            launcher = batch / "capture_mixmhcpred.sh"
            shutil.copyfile(SCRIPT_ROOT / "capture_mixmhcpred.sh", launcher)
            launcher.chmod(0o700)
            env["HLA114_SOFTWARE"] = str(software)
            env["MIXMHC_RAW_DIRECTORY"] = str(batch)
            command = [
                str(software / "PRIME-2.1/PRIME"),
                "-i",
                str(sequence_file),
                "-o",
                str(batch / "predictions.txt"),
                "-a",
                compact,
                "-mix",
                str(launcher),
            ]
            cwd = software / "PRIME-2.1"
        elif tool.startswith("bigmhc"):
            input_file = batch / "input.csv"
            pairs[["hla_allele", "peptide_sequence"]].rename(
                columns={"hla_allele": "mhc", "peptide_sequence": "pep"}
            ).to_csv(input_file, index=False)
            model = tool.split("_")[1]
            command = [
                str(software / "envs/bigmhc_1_0/bin/python"),
                str(software / "bigmhc-v1.0/src/predict.py"),
                f"-i={input_file}",
                f"-m={model}",
                "-a=0",
                "-p=1",
                "-c=1",
                "-d=cpu",
                f"-b={BIGMHC_BATCH_SIZE}",
                "-j=2",
                "-f=2",
                "-z=0",
                "-v=1",
                f"-o={batch / 'predictions.csv'}",
            ]
            cwd = software / "bigmhc-v1.0/src"
        elif tool == "deephlapan":
            input_file = batch / "input.csv"
            native_input = pairs[["peptide_sequence", "hla_native"]].rename(
                columns={"peptide_sequence": "peptide", "hla_native": "HLA"}
            )
            native_input["Annotation"] = (
                "population|" + native_input.HLA + "|" + native_input.peptide
            )
            native_input[["Annotation", "HLA", "peptide"]].to_csv(input_file, index=False)
            env["PYTHONPATH"] = str(software / "deephlapan-v1.1.1")
            command = [
                str(software / "envs/deephlapan_1_1_1/bin/python"),
                str(software / "deephlapan-v1.1.1/bin/deephlapan"),
                "-F",
                str(input_file),
                "-O",
                str(batch),
            ]
            cwd = software / "deephlapan-v1.1.1"
        else:
            # Each HLAthena batch must support the lengths included in this run.
            assert available.groupby("hla_allele").peptide_length.nunique().eq(len(lengths)).all()
            input_file = batch / "peptides.tsv"
            pd.DataFrame({"pep": sorted(pairs.peptide_sequence.unique())}).to_csv(
                input_file, sep="\t", index=False
            )
            run_dir = batch / "population"
            run_dir.mkdir()
            models = software / "hlathena/models"
            wrapper = software / "hlathena/predict_population_offline.bash"
            cache = task / "tmp/hlathena_cache"
            cache.mkdir(parents=True, exist_ok=True)
            env["THEANO_FLAGS"] = "base_compiledir=" + str(cache)
            command = [
                SINGULARITY,
                "exec",
                "--bind",
                str(task) + ":" + str(task),
                "--bind",
                str(cache) + ":" + str(cache),
                "--bind",
                str(models) + ":/models",
                "--bind",
                str(models / "models_panpan") + ":/models_panpan",
                "--bind",
                str(wrapper) + ":/pred/predict_population_offline.bash",
                str(software / "hlathena/hlathena-external.sif"),
                "/pred/predict_population_offline.bash",
                "--runID",
                "population",
                "--rundir",
                str(run_dir),
                "--peptides",
                str(input_file),
                "--peptide_col_name",
                "pep",
                "--alleles",
                compact,
                "--assign_by_ranks_or_scores",
                "ranks",
                "--assign_threshold",
                "2",
                "--run_ctex",
                "false",
            ]

        with (batch / "stdout.log").open("w") as stdout, (batch / "stderr.log").open("w") as stderr:
            subprocess.run(command, cwd=cwd, env=env, stdout=stdout, stderr=stderr, check=True)
        native_batches.append(batch)
    return work, requested, native_batches
