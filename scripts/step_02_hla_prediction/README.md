# Peptide-only HLA-I prediction

Use [predict.py](predict.py) with one peptide or a collection of peptides. The input needs no header, HLA allele list, patient labels, event IDs or external configuration. The study panel of 114 alleles is defined directly in Python.

```bash
python -B scripts/step_02_hla_prediction/predict.py < peptides.txt
```

```python
from scripts.step_02_hla_prediction.predict import predict

table = predict(["ACDEFGHI", "ACDEFGHL"], output="example_predictions")
```

Sequences must contain 8–11 standard uppercase amino acids. Duplicate sequences are collapsed. Isoleucine and leucine remain distinct. A single sequence produces 114 rows. Use a fresh output path for each input pool. The default output is `predictions/peptide_hla_predictions.tsv.gz`. Raw tool output, score coverage and missingness are retained under `predictions/raw/`.

## Native software

The prediction code requires Linux, Python with NumPy, pandas and PyArrow, and the external native tools. Supply those tools and their model files under `/opt/gcneo/tools` or pass a different `software` directory to `predict`. The integrations are in [native.py](native.py) and the native score readers are in [parsers.py](parsers.py). The workflow runs the tools sequentially and requires no LSF submission.

| Tool | Files or directories under the software root |
| --- | --- |
| NetMHCpan | `netMHCpan-4.2c/` with its native executable and pseudo-sequence data |
| MHCflurry | `envs/mhcflurry_2_2_1/` and `mhcflurry_models/` with affinity calibration |
| HLAthena | `hlathena/hlathena-external.sif`, `hlathena/models/`, and `hlathena/predict_population_offline.bash` with model fetching disabled. Singularity must be on PATH. |
| PRIME and MixMHCpred | `PRIME-2.1/`, `MixMHCpred-3.0/` and `envs/prime_2_1/` |
| BigMHC EL and IM | `bigmhc-v1.0/` and `envs/bigmhc_1_0/` |
| DeepHLApan | `deephlapan-v1.1.1/` and `envs/deephlapan_1_1_1/` |

The [MIT License](../../LICENSE) covers the original integration code. Third-party tools, model weights and reference data remain subject to their respective licenses and access terms. Obtain the predictors and models from their providers and follow the terms for the versions you use. For example, [PRIME 2.1](https://github.com/GfellerLab/PRIME) and [MixMHCpred 3.0](https://github.com/GfellerLab/MixMHCpred) require separate licensing for for-profit use. [BigMHC](https://github.com/KarchinLab/bigmhc/blob/master/LICENSE) also distinguishes commercial from noncommercial use.

The package does not redistribute predictor binaries, licensed resources or model weights. A missing native executable or unexpected loss of supported pairs stops the run. Missing native coverage is reported by tool, allele and length. Keep assertions enabled.

## Interpretation

Each output row represents one peptide–allele pair. The original native scores remain separate from prediction labels. NetMHCpan uses the smaller EL and Neo ranks. MHCflurry uses affinity percentile, HLAthena uses the native percentile rank and MixMHCpred uses the binding percentile from the PRIME workflow.

BigMHC EL and DeepHLApan binding are ranked within the **submitted peptide pool**, separately by allele and peptide length. The percentile equals 100 times the maximum tied rank divided by the number of distinct submitted peptides of that length. For one peptide of a given length this percentile is 100 when the score is available. For publication comparisons, submit each complete S4 source pool separately. Mixing sources, splitting a pool or submitting only selected sequences changes these two percentiles. Do not combine the original and updated Editing pools.

A rank or percentile at most 2 provides binding or presentation prediction support. PRIME rank at most 2, BigMHC IM above 0.5 or DeepHLApan IM above 0.5 provides IM prediction support. Joint support requires both components on the same peptide–allele pair. Preserve missing scores. These computations cannot demonstrate endogenous presentation or T-cell reactivity.
