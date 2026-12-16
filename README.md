# GCneoAtlas

**Shared candidate antigens in gastric and gastroesophageal junction cancers**

[Browse the atlas](https://comics.med.sustech.edu.cn/GCneoAtlas/) · [Workflow](scripts/README.md) · [HLA-I prediction](scripts/step_02_hla_prediction/README.md) · [Acknowledgments](#acknowledgments) · [Citation](#citation) · [Contact](#contact) · [License](LICENSE)

GCneoAtlas links recurrent genomic and transcriptomic events to the peptide sequences they can encode. This repository accompanies the study *Landscape of shared candidate antigens from diverse molecular sources in gastric cancer*.

We first estimate the proportion of evaluable patients who carry each molecular event, independently of HLA genotype. We then reconstruct the coding sequences of recurrent events, identify candidate peptides and predict their presentation across 114 human leukocyte antigen class I (HLA-I) alleles.

## Study design

Seven workflows cover eight molecular sources. Single-nucleotide variants (SNVs) and insertions or deletions (indels) share one workflow. Each row below links to the corresponding analysis entry point.

| Molecular source | Unit of analysis | Recurrence criterion |
| --- | --- | --- |
| [SNVs and indels](scripts/step_01_discovery/source_01_snv_indel/run_pipeline.py) | Protein hotspot group | Detected in both COSMIC v104 and cBioPortal, with a frequency ≥1% in at least one resource |
| [Gene fusions](scripts/step_01_discovery/source_02_gene_fusion/run_pipeline.py) | Ordered partner genes and exact breakpoints | ≥1% of eligible patients after filtering against adjacent tissue |
| [Neojunctions](scripts/step_01_discovery/source_03_neojunction/run_pipeline.py) | Unannotated splice junction assigned to a gene and strand | Tumor-selective usage in ≥10% of eligible pairs |
| [Retained introns](scripts/step_01_discovery/source_04_intron_retention/run_pipeline.py) | Retained interval and flanking exon boundaries | ≥10% of registered pairs, with ≥3 positive patients and ≥30 pairs |
| [Annotated splice junctions](scripts/step_01_discovery/source_05_annotated_splice_junction/run_pipeline.py) | Gene-specific junction matching two adjacent annotated exons | Tumor-selective usage in ≥10% of eligible pairs |
| [RNA editing](scripts/step_01_discovery/source_06_rna_editing/run_pipeline.py) | Genomic site, substitution and transcript strand | Tumor-positive and adjacent-negative in ≥10% of pairs, with shared A-to-I sites advancing to peptide reconstruction |
| [Tumor-associated isoforms](scripts/step_01_discovery/source_07_taa_isoform/run_pipeline.py) | Individual transcript isoform | Paired overexpression in ≥10% of patients and median tumor expression >10 TPM among positive pairs |

The mutation analysis uses separate denominators for COSMIC and cBioPortal. Each source workflow also evaluates transcript identity, coding potential, normal-tissue expression or alternative peptide origins as appropriate. Expression is measured in transcripts per million (TPM).

A patient with several peptide windows from one event contributes once to that event's carrier count. The same peptide can arise from several events. Neither event recurrence nor a predicted peptide–HLA interaction establishes endogenous presentation or T-cell recognition.

## Analysis workflow

| Stage | Analysis | Principal output |
| --- | --- | --- |
| S0 | Identify source events and quantify recurrence | Carrier evidence, eligible populations and frequencies |
| S1 | Map events to transcripts | Transcript assignments and selection records |
| S2 | Reconstruct coding sequences | Transcript-specific coding and protein sequences |
| S3 | Generate candidate peptides | Peptide sequences, positions and links to source events |
| S4 | Assess reference matches and normal-tissue evidence | Candidate membership, exclusion reasons and `peptides.txt` |
| [HLA-I prediction](scripts/step_02_hla_prediction/predict.py) | Score each distinct peptide against the study panel | One row per peptide–allele pair, with native scores and derived labels |

For RNA editing, S0 calls substitutions in paired samples and S1 applies the recurrence criterion. The [workflow map](scripts/README.md) describes each stage and maps the seven source directories to their data locations.

## Installation and validation

Run the commands from the repository root in an isolated Linux environment with Python 3.11. The tumor-associated isoform workflow also requires Rscript, `data.table` and `matrixStats`.

```bash
python -m pip install -r requirements.txt
python -B tests/test_public_code.py
```

The test suite uses synthetic records to check selection rules, sequence orientation, peptide identity and score interpretation. It imports all 35 discovery stage entry points. The prediction interface tests simulate calls to the external models.

<details>
<summary>Tested software environment</summary>

All 22 tests passed on Linux with Python 3.11.15. The table records the environment used to test this code distribution. The [requirements file](requirements.txt) lists direct dependencies without version pins.

| Component | Tested versions |
| --- | --- |
| Sequence and annotation processing | Biopython 1.88, gffutils 0.14, pyfaidx 0.9.4, pysam 0.24.1, pyahocorasick 2.3.1 |
| Numerical analysis | NumPy 2.4.6, SciPy 1.17.1 |
| Tables and storage | DuckDB 2.0.1, pandas 3.1.2, Polars 2.2.0, PyArrow 26.0.1, openpyxl 3.1.5 |

Keep Python assertions enabled. The tests do not require patient data or native prediction software. Reproduction of the study results requires the corresponding input data, references and tool installations.

</details>

## Running the analyses

### Discovery from molecular data

Choose one source from the [study design](#study-design) table and run its `run_pipeline.py`. The branches run independently. The following example starts from filtered fusion calls.

```bash
python -B scripts/step_01_discovery/source_02_gene_fusion/run_pipeline.py
```

The workflow writes a sorted list of distinct 8–11 amino acid sequences to `04_risk_annotation/peptides.txt`. The upstream tables retain every event, transcript and peptide occurrence needed to interpret the list.

<details>
<summary>Input files and reference resources by source</summary>

The workflows start from processed molecular data. This distribution covers candidate discovery and HLA-I prediction. Experimental assays, proteomic analyses and figure generation fall outside its scope. Supply inputs locally under `02_publication_mainline/<branch>/01_input/` unless a different path is specified below. External reference paths default to `/opt/gcneo/data`. Each runner defines its parameters in code.

#### SNVs and indels

The [mutation workflow](scripts/step_01_discovery/source_01_snv_indel/run_pipeline.py) requires the following inputs relative to `02_publication_mainline/01_SNV_INDEL/`.

| Directory | Files |
| --- | --- |
| `08_cbioportal_expansion/02_output/` | `06_cross_resource_annotation_frequencies.tsv` and `07_cross_resource_hotspot_groups.tsv` |
| `08_cbioportal_expansion/01_input/` | `02_mutation_records.tsv.gz` and the original mutation annotation format (MAF) files referenced in the table |
| `05_cosmic_v104/01_input/` | `05_included_somatic_records.tsv.gz` |
| `05_cosmic_v104/04_sequence_pipeline/00_event_frequency/` | `02_variant_protein_event_map.tsv` with reviewed transcript assignments |

The [source preparation scripts](scripts/step_01_discovery/source_01_snv_indel/s0_event_frequency/source_preparation) describe upstream processing. Match each variant to the GRCh38 or GRCh37-mapped GENCODE v49 resources and HGNC annotations specified in [S0](scripts/step_01_discovery/source_01_snv_indel/s0_event_frequency/run_event_frequency.py). [S2](scripts/step_01_discovery/source_01_snv_indel/s2_sequence_context/06_dual_resource_rules.py) retains distinct isoform effects and verifies the reviewed stop-loss and transcript assignments.

#### Gene fusions

S0 reads prefiltered `tumor_specific_fusion_event_master.tsv` files. Before running S0, retain high- or medium-confidence Arriba calls supported by at least three split reads and discordant pairs combined. Exclude calls observed in matched or study-pooled adjacent tissue.

The [caller input definitions](scripts/step_01_discovery/source_02_gene_fusion/s0_event_frequency/cohort_inputs.py) identify the event, junction, epitope and eligibility tables. Supply `data/processed/02_fusion_patient_mapping/<cohort_id>_sample_to_patient.tsv` with `sample_id` and `patient_id`.

#### Splice junctions and retained introns

- `data/paired_samples.tsv` contains `study`, `patient_id`, `sample_id` and `sample_role` (`Tumor` or `Normal`). The junction workflows also use `sj_path` and `rsem_gene_path` for STAR and RSEM. S4 uses the pairs standardized in S0.
- `data/tumor_transcript_tpm.tsv.gz` contains `transcript_id`, `gene_id` and one `<patient_id>.Tumor_TPM` column per tumor. Preserve transcript versions, zero measurements and unique de-identified patient keys.
- The [junction references](scripts/step_01_discovery/shared/junctions.py) include GENCODE v49, GTEx junction counts, tissue annotations and a contaminant reference. The normal-tissue screen evaluates junction support by parent tissue.
- Retained intron analysis uses rMATS counts, its own S0 carrier map, transcript expression and the reference cDNA `02_publication_mainline/03b_RI/01_input/uniprot_source_cdna/AK075134.embl`.

#### RNA editing

Place the REDItools2 tables, reference sequences, coding annotations, masks and REDIportal inputs under `02_publication_mainline/04_editing/01_input/`. The default `rna376` analysis uses `manifests/paired_376.tsv`. For the matched-DNA subset, set `COHORT` to `discovery23` in the [runner](scripts/step_01_discovery/source_06_rna_editing/run_pipeline.py) and supply `manifests/paired_discovery23.tsv` and `manifests/dna_discovery23.tsv`. The two cohorts have separate denominators and outputs.

#### Tumor-associated isoforms

Supply `rsem_samples.tsv` with three tab-separated columns in this order, `patientID`, `condition` and `file_path`. Include one `Tumor` and one `Normal` record for every eligible patient. Relative paths resolve from the sample sheet. The workflow also uses GENCODE v49 sequences, the transcript registry and reference proteomes.

#### Normal-tissue transcript expression

Both the isoform and retained intron workflows use the [30 measured GTEx v11 tissues](scripts/step_01_discovery/shared/tissues.py). Additional names in the tissue vocabulary represent aliases.

- The isoform workflow reads `gtex_v11_transcript_tissue_tpm.tsv` with one record per transcript and tissue. Use the [eight-column schema](scripts/step_01_discovery/source_07_taa_isoform/s0_event_frequency/04_gtex.py), versioned ENST identifiers and `GTEx_V11_GENCODE_v47` in `annotation_release`.
- The retained intron workflow reads `GTEx_V11_All_Tissues_median_wide_form.csv` with `transcript_id` and the 30 tissue columns. Check the file's original release information because the matrix does not encode its annotation version.

</details>

<details>
<summary>Output directories and computational resources</summary>

| Workflow | Directory containing `04_risk_annotation/` |
| --- | --- |
| SNVs and indels, fusions, both junction workflows and tumor-associated isoforms | `02_publication_mainline/<branch>/02_output/` |
| Retained introns | `02_publication_mainline/03b_RI/` |
| RNA editing | `02_publication_mainline/04_editing/02_output/<cohort>/` |

Stages run in sequence within each branch. The junction workflows use worker processes and DuckDB. RNA editing uses parallel workers for paired calls and protein matching. The multicore isoform analysis uses R matrix operations. Retained intron S0 can require substantial memory for patient–event records.

Use dedicated working directories because some stages replace previous outputs. Keep raw inputs read-only and store sample mappings, logs and intermediate tables in a private workspace.

</details>

### Prediction from peptide sequences

Install the [native predictors and model resources](scripts/step_02_hla_prediction/README.md) separately. Supply one uppercase sequence of 8–11 amino acids per line without a header. Alternatively, use the `peptides.txt` file from any completed discovery workflow.

```bash
python -B scripts/step_02_hla_prediction/predict.py < peptides.txt
```

The same predictor accepts sequences directly in Python.

```python
from scripts.step_02_hla_prediction.predict import predict

results = predict(["ACDEFGHI", "ACDEFGHL"], output="example_predictions")
```

The command-line workflow writes `predictions/peptide_hla_predictions.tsv.gz`. Each unique peptide contributes 114 rows. Leucine and isoleucine remain distinct. Tool-specific scores are missing where native coverage is unavailable.

**Submit each complete source pool separately.** BigMHC EL and DeepHLApan binding percentiles depend on the other peptides of the same length scored against the same allele. Splitting or combining pools changes the denominator. [Scoring rules](scripts/step_02_hla_prediction/README.md) describe how binding or presentation support and immunogenicity predictions are combined for the same peptide–allele pair.

## Authors and affiliations

**Code and computational analysis** — Junhao Huang, The Sixth Affiliated Hospital, Sun Yat-sen University, Guangzhou, China.

Junhao Huang and Shimin Shuai conceived and designed the study. Shimin Shuai, Yang Li and Zuli Yang supervised the research.

**[The Computational Omics Lab (COmics Lab)](https://github.com/comics-bio)**

Department of Human Cell Biology and Genetics, School of Medicine, Southern University of Science and Technology, Shenzhen, China. The laboratory is led by [Shimin Shuai](https://www.sustech.edu.cn/en/faculties/shiminshuai.html).

## Acknowledgments

### RNA splicing

We thank Darwin W. Kwok, Nicholas O. Stevers, Iñaki Etxeberria, Hideho Okada and their colleagues for sharing the [Spatial Splicing-derived Neoantigen Identifier Pipeline (SSNIP)](https://github.com/dakwok/SSNIP/tree/113769802a789b14774cea057d6279d166f44510) alongside their 2025 *Nature* study, [*Tumour-wide RNA splicing aberrations generate actionable public neoantigens*](https://doi.org/10.1038/s41586-024-08552-0).

We used the SSNIP code as a reference when developing the [GCneoAtlas neojunction workflow](scripts/step_01_discovery/source_03_neojunction/), particularly for identifying unannotated junctions, estimating local junction usage and selecting transcripts for sequence reconstruction. For the GC/GEJC cohorts, we compared each tumor with its matched adjacent tissue and assessed normal junction usage separately within each GTEx parent tissue.

### HLA-I prediction

We thank the following research teams for developing the tools used in our HLA-I analysis. Each tool links to its methods paper.

| Tool | Research team | Contribution to GCneoAtlas |
| --- | --- | --- |
| [NetMHCpan](https://doi.org/10.3389/fimmu.2025.1616113) | Jonas Birkelund Nilsson, Jason Greenbaum, Bjoern Peters and Morten Nielsen | Lower of the EL and Neo percentile ranks for each peptide–allele pair |
| [MHCflurry](https://doi.org/10.1016/j.cels.2020.06.010) | Timothy J. O’Donnell, Alex Rubinsteyn and Uri Laserson | Peptide–HLA binding affinity percentile |
| [HLAthena](https://doi.org/10.1038/s41587-019-0322-9) | Siranush Sarkizova, Susan Klaeger, Phuong M. Le, Derin B. Keskin and colleagues | Allele-specific presentation ranks from the MSi model |
| [MixMHCpred](https://doi.org/10.1186/s13073-025-01450-8) | Daniel M. Tadros, Julien Racle and David Gfeller | Peptide–HLA binding ranks used by PRIME |
| [PRIME](https://doi.org/10.1016/j.cels.2022.12.002) | David Gfeller, Julien Schmidt, Giancarlo Croce, Alexandre Harari and colleagues | Predicted immunogenicity ranks |
| [BigMHC](https://doi.org/10.1038/s42256-023-00694-6) | Benjamin Alexander Albert, Yunxiao Yang, Xiaoshan M. Shao, Rachel Karchin and colleagues | Separate scores for presentation (EL) and immunogenicity (IM) |
| [DeepHLApan](https://doi.org/10.3389/fimmu.2019.02559) | Jingcheng Wu, Wenzhe Wang, Jiucheng Zhang, Shuqing Chen and colleagues | Peptide–HLA binding and immunogenicity scores |

The [prediction guide](scripts/step_02_hla_prediction/README.md) describes the software versions, model resources and how we combined scores for each peptide–allele pair.

## Citation

If you use GCneoAtlas in your research, please cite the accompanying article.

Huang J, Cheng L, Chen X, et al. Landscape of shared candidate antigens from diverse molecular sources in gastric cancer. Unpublished manuscript, 2026.

## Contact

For questions about GCneoAtlas or the analyses described in the manuscript, contact Junhao Huang at <huangjh93@mail2.sysu.edu.cn>.

## License

The [MIT License](LICENSE) applies to the original workflow code and documentation. Include the copyright and permission notices when redistributing copies or substantial portions of the software.

The repository excludes patient records, licensed datasets, third-party software and model weights. Obtain these resources under their respective terms. In particular, consult the conditions for [NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/), [PRIME](https://github.com/GfellerLab/PRIME), [MixMHCpred](https://github.com/GfellerLab/MixMHCpred) and [BigMHC](https://github.com/KarchinLab/bigmhc/blob/master/LICENSE) before commercial use.
