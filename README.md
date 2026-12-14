# GC/GEJC antigen discovery and HLA-I prediction

GCneoAtlas contains the computational workflow for *Landscape of shared candidate antigens from diverse molecular sources in gastric cancer*. It covers gastric cancer and gastroesophageal junction cancer (GC/GEJC). The seven source workflows treat SNVs and indels together in the mutation branch.

[Discovery](scripts/README.md) starts from processed molecular observations and produces an exact peptide list for each source. [HLA-I prediction](scripts/step_02_hla_prediction/README.md) can also run independently from a peptide list. Event recurrence is assessed before HLA prediction. A model score cannot establish natural presentation, allele restriction, T-cell recognition or clinical benefit.

## Authors and research team

**Code and computational analysis** — Junhao Huang, The Sixth Affiliated Hospital, Sun Yat-sen University, Guangzhou, China.

**Research group** — [Computational Omics Lab (COmics Lab)](https://comics.bio/), Department of Human Cell Biology and Genetics, School of Medicine, Southern University of Science and Technology (SUSTech), Shenzhen, China. [Shimin Shuai](https://www.sustech.edu.cn/en/faculties/shiminshuai.html) leads the laboratory.

Junhao Huang and Shimin Shuai conceived and designed the study. Shimin Shuai, Yang Li and Zuli Yang supervised the study. The software credit identifies the computational author. The accompanying manuscript lists all study authors and contributions.

## Citation and scope

Suggested software citation — Huang J. *GC/GEJC antigen discovery and HLA-I prediction* [computer software]. Please identify the exact release or commit used. Machine-readable metadata are available in [CITATION.cff](CITATION.cff). Cite the study, datasets and native prediction tools separately when reporting results.

This distribution includes discovery through S4 and the 114-allele prediction code. Study records, clinical identifiers, third-party software, reference databases, model weights, experimental protocols and figure-generation scripts are outside its scope. Access to the original analysis inputs is required to reproduce the study results.

## Step 1. Run discovery

Use Linux and Python 3.11 or a compatible version. Install the analysis dependencies in an isolated environment. TAA also uses Rscript with `data.table` and `matrixStats`. Run Python without optimization so scientific checks remain active.

```bash
python -m pip install -r requirements.txt
python -B tests/test_public_code.py
```

The tests use synthetic records and import each discovery stage in an isolated process. Native model calls in the interface test are simulated. Passing the tests confirms local interfaces and selected biological rules. Reproducing the cohort analysis and benchmarking native model execution require the study data and separate tool installations. The requirements file lists direct dependencies without pinning an exact historical environment.

### Tested environment

All 22 local tests passed on the following environment, including imports of all 35 source-stage entry points. These versions document the software checks for this distribution.

Python 3.11.15 on Linux with Biopython 1.88, DuckDB 2.0.1, gffutils 0.14, NumPy 2.4.6, openpyxl 3.1.5, pandas 3.1.2, Polars 2.2.0, pyahocorasick 2.3.1, PyArrow 26.0.1, pyfaidx 0.9.4, pysam 0.24.1 and SciPy 1.17.1.

### Discovery commands

Choose the branch that matches your input. The commands are independent. Run them from the repository root in a private analysis workspace. Each `run_pipeline.py` sets its parameters in code, launches stages in separate processes and stops on failure. No external configuration file needs to be supplied. Reference genomes, input tables, transcript expression and licensed resources must be provided locally.

| Analysis | Command |
| --- | --- |
| SNVs and indels from COSMIC v104 and expanded cBioPortal | `python -B scripts/step_01_discovery/source_01_snv_indel/run_pipeline.py` |
| Gene fusions | `python -B scripts/step_01_discovery/source_02_gene_fusion/run_pipeline.py` |
| Neojunctions | `python -B scripts/step_01_discovery/source_03_neojunction/run_pipeline.py` |
| Retained introns | `python -B scripts/step_01_discovery/source_04_intron_retention/run_pipeline.py` |
| Annotated splice junctions | `python -B scripts/step_01_discovery/source_05_annotated_splice_junction/run_pipeline.py` |
| Paired RNA editing | `python -B scripts/step_01_discovery/source_06_rna_editing/run_pipeline.py` |
| Tumour-associated transcript isoforms | `python -B scripts/step_01_discovery/source_07_taa_isoform/run_pipeline.py` |

S0 establishes source evidence and recurrence. S1 resolves transcript relationships, S2 reconstructs sequence context, S3 generates peptide occurrences and S4 applies source-specific reference and normal-tissue filters. In paired RNA editing, S0 calls paired RNA sites and S1 applies the recurrence gate.

### Inputs

The [workflow map](scripts/README.md) links each source to its data directory. The default location for branch data is `02_publication_mainline/<branch>/01_input/`. External reference paths start at `/opt/gcneo/data`. See each script's parameter section for resource names. The package includes code only. Use the matching genome build and annotation for each source.

- **Mutations.** Use [one SNV/indel workflow](scripts/step_01_discovery/source_01_snv_indel/run_pipeline.py). [S0](scripts/step_01_discovery/source_01_snv_indel/s0_event_frequency/run_event_frequency.py) retains protein hotspot groups observed in both COSMIC v104 and expanded cBioPortal when at least one resource reaches 1% recurrence. Denominators remain resource-specific. [S2](scripts/step_01_discovery/source_01_snv_indel/s2_sequence_context/06_dual_resource_rules.py) retains distinct isoform effects and verifies the reviewed stop-loss and transcript annotation cases. See [mutation inputs](#mutation-inputs) below.
- **Fusion.** S0 starts from processed `tumor_specific_fusion_event_master.tsv` files. Upstream preparation must retain high- or medium-confidence Arriba calls with at least three combined split reads and discordant pairs, and exclude calls observed in matched or study-pooled adjacent tissue. The public workflow computes ordered exact-breakpoint recurrence on those filtered calls. [Caller inputs](scripts/step_01_discovery/source_02_gene_fusion/s0_event_frequency/cohort_inputs.py) identify the event, junction, epitope and eligibility tables. Supply `data/processed/02_fusion_patient_mapping/<cohort_id>_sample_to_patient.tsv` with `sample_id` and `patient_id`. No historical patient mapping seal is required.
- **Splicing and intron retention.** Use `data/paired_samples.tsv` with `study`, `patient_id`, `sample_id` and `sample_role` (Tumor or Normal). The two junction workflows also use `sj_path` and `rsem_gene_path` for STAR and RSEM. Junction S4 uses the standardized pairs written by its own S0. The expression matrix `data/tumor_transcript_tpm.tsv.gz` has columns `transcript_id`, `gene_id` and one `<patient_id>.Tumor_TPM` per tumor. Preserve transcript versions and zero TPM values. Use de-identified pair keys unique across the cohort. The matrix and sample table are analysis data. [Junction references](scripts/step_01_discovery/shared/junctions.py) include GENCODE v49, GTEx junction counts, tissue mapping and the contaminant reference. RI uses rMATS, the current S0 positive event map, the tumor matrix, GTEx transcript medians and the reference cDNA `03b_RI/01_input/uniprot_source_cdna/AK075134.embl`. RI can run independently of the TAA and neojunction outputs.
- **Editing.** Use the processed REDItools2 pair table and coding, reference, mask and REDIportal inputs below `04_editing/01_input`. The [runner](scripts/step_01_discovery/source_06_rna_editing/run_pipeline.py) defaults to `rna376` and reads `manifests/paired_376.tsv`. Set `COHORT` to `discovery23` for the discovery subset with its paired and DNA manifests. Keep the cohorts separate. The analysis retains pair and coverage information needed to estimate recurrence.
- **TAA.** Supply `rsem_samples.tsv` with exactly three tab-separated columns in order, `patientID`, `condition` and `file_path`. Use one Tumor and one Normal row per complete pair. Relative file paths resolve from the sample sheet. Include all eligible pairs, including those without candidates. The submitted sheet defines the denominator. Also provide `gtex_v11_transcript_tissue_tpm.tsv`, GENCODE v49 references, the transcript registry and reference proteomes. There is no separate patient list or filename-based identity reconstruction.

### Normal-tissue expression data

Use the [study tissue definitions](scripts/step_01_discovery/shared/tissues.py) for the 30 measured GTEx v11 tissues in the TAA and retained-intron analyses. The broader tissue name vocabulary also contains aliases. Do not use all vocabulary entries as the measured panel.

- The TAA long table requires the versioned ENST, one record per measured tissue, and `annotation_release` equal to `GTEx_V11_GENCODE_v47`. Use the [eight-column header and classification rules](scripts/step_01_discovery/source_07_taa_isoform/s0_event_frequency/04_gtex.py).
- The RI expression matrix requires `transcript_id` and all 30 tissue columns in `GTEx_V11_All_Tissues_median_wide_form.csv`. Verify the v11 origin of this file before running the analysis. The column names alone cannot verify its provenance.
- Junction background testing uses sample-level reads and a parent-tissue positive rate. Its denominator and thresholds are separate from the transcript TPM tables.

### Mutation inputs

Place the prepared inputs under `02_publication_mainline/01_SNV_INDEL/`. The [source preparation scripts](scripts/step_01_discovery/source_01_snv_indel/s0_event_frequency/source_preparation) document upstream data processing. Run the branch once with `python -B scripts/step_01_discovery/source_01_snv_indel/run_pipeline.py`.

| Subdirectory | Required study data |
| --- | --- |
| `08_cbioportal_expansion/02_output/` | `06_cross_resource_annotation_frequencies.tsv` and `07_cross_resource_hotspot_groups.tsv` |
| `08_cbioportal_expansion/01_input/` | `02_mutation_records.tsv.gz` and access to the original MAF files referenced by its source-file column |
| `05_cosmic_v104/01_input/` | `05_included_somatic_records.tsv.gz` |
| `05_cosmic_v104/04_sequence_pipeline/00_event_frequency/` | `02_variant_protein_event_map.tsv` for previously reviewed transcript assignments |

Use the HGNC table and paired GRCh38 and GRCh37-mapped GENCODE v49 resources named in [S0](scripts/step_01_discovery/source_01_snv_indel/s0_event_frequency/run_event_frequency.py). These data and the reviewed variant-to-transcript map are required for this study workflow. The final peptide list is `02_publication_mainline/01_SNV_INDEL/02_output/04_risk_annotation/peptides.txt`.

### Computational resources

Run one source at a time unless you have budgeted for simultaneous runs. The mutation, fusion and RI discovery drivers run their stages sequentially. The junction workflows use worker processes and DuckDB. Editing uses parallel workers for paired calls and protein matching. The TAA multi-core path uses R and matrix operations. See each branch runner for the active settings. The shared launcher limits nested Polars and numerical library threads.

RI S0 can use substantial memory for patient-by-event records. The predictor requests one row per unique peptide and allele and integrates the complete score grid. Plan memory for all 114 alleles. To preserve the study's ranking denominator, submit a complete source pool in one run.

### Outputs

Alongside the full S4 membership table, `04_risk_annotation/peptides.txt` contains sorted unique retained HLA-I sequences. Identical sequences can come from multiple events. The upstream membership and occurrence tables retain these links. Prediction does not determine membership.

| Workflow | Directory containing `04_risk_annotation` |
| --- | --- |
| Most branches | `02_publication_mainline/<branch>/02_output/` |
| Retained introns | `02_publication_mainline/03b_RI/` |
| Editing | `02_publication_mainline/04_editing/02_output/<cohort>/` |

**Keep raw inputs read-only.** Some stages replace their previous outputs on rerun. Use dedicated output directories and keep logs, generated tables, sample paths and mapping files private. The repository excludes study records, raw results, model weights, laboratory design, plotting code and the previous branch-level HLA workflow.

## Step 2. Predict from sequences

After installing the native tools, run the predictor from the repository root.

```bash
python -B scripts/step_02_hla_prediction/predict.py < peptides.txt
```

Use the output from one discovery branch or supply one uppercase peptide per line, without a header. You can also pass a sequence directly in Python.

```python
from scripts.step_02_hla_prediction.predict import predict

results = predict("ACDEFGHI")
```

The example illustrates input syntax only. The predictor returns one row per exact sequence and HLA-I allele. It needs no patient identifiers, event labels, HLA typing, external panel, configuration files or scheduler. Read the [scoring and software notes](scripts/step_02_hla_prediction/README.md) before interpreting pool percentiles.

For example, after completing the Fusion workflow, run

```bash
python -B scripts/step_02_hla_prediction/predict.py < 02_publication_mainline/02_fusion/02_output/04_risk_annotation/peptides.txt
```

## License and third-party resources

The [MIT License](LICENSE) applies to the original GCneoAtlas workflow code and accompanying documentation. Include the copyright and permission notices in all copies or substantial portions of this software.

Each database, predictor and model is subject to its own terms. Obtain applicable access and licenses independently. Consult the providers for [NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/), [PRIME](https://github.com/GfellerLab/PRIME), [MixMHCpred](https://github.com/GfellerLab/MixMHCpred) and [BigMHC](https://github.com/KarchinLab/bigmhc/blob/master/LICENSE) before commercial use. The workflow license grants no rights to third-party data or software.
