# Workflow

Start with any one discovery source or go directly to [HLA-I prediction](step_02_hla_prediction/README.md) with a peptide list. The source numbers identify parallel branches. They do not imply an execution order between sources.

```text
step_01_discovery/
    source_01_snv_indel/
    source_02_gene_fusion/
    source_03_neojunction/
    source_04_intron_retention/
    source_05_annotated_splice_junction/
    source_06_rna_editing/
    source_07_taa_isoform/
    shared/

    Each source runs S0 → S1 → S2 → S3 → S4
                                      ↓
                                 peptides.txt
                                      ↓
step_02_hla_prediction/
    predict.py → peptide_hla_predictions.tsv.gz
```

## Step 1. Discover candidate peptides

Each source has one `run_pipeline.py` entry point. Run it from the repository root. The data directories below are relative to `02_publication_mainline/`. Their identifiers stay fixed to preserve study provenance.

| Source and entry point | Data directory |
| --- | --- |
| [01 · SNVs and indels](step_01_discovery/source_01_snv_indel/run_pipeline.py) | `01_SNV_INDEL/` |
| [02 · Gene fusions](step_01_discovery/source_02_gene_fusion/run_pipeline.py) | `02_fusion/` |
| [03 · Neojunctions](step_01_discovery/source_03_neojunction/run_pipeline.py) | `03_splicing/` |
| [04 · Retained introns](step_01_discovery/source_04_intron_retention/run_pipeline.py) | `03b_RI/` |
| [05 · Annotated splice junctions](step_01_discovery/source_05_annotated_splice_junction/run_pipeline.py) | `03c_annotated_SJ/` |
| [06 · RNA editing](step_01_discovery/source_06_rna_editing/run_pipeline.py) | `04_editing/` |
| [07 · Tumour-associated isoforms](step_01_discovery/source_07_taa_isoform/run_pipeline.py) | `05_TAA/` |

| Stage directory within each source | Main task |
| --- | --- |
| `s0_event_frequency/` | Assemble source evidence and measure recurrence. Editing starts with paired calls. |
| `s1_event_transcript/` | Map events to transcripts and apply the paired Editing recurrence filter. |
| `s2_sequence_context/` | Reconstruct and validate coding sequences. |
| `s3_peptide/` | Generate peptide occurrences and preserve their origins. |
| `s4_risk_annotation/` | Apply source-specific filters and export retained HLA-I sequences. |

[Shared discovery code](step_01_discovery/shared) handles stage execution, table keys, expression aggregation and reference policies used across sources. The [main README](../README.md) describes data preparation and output paths.

## Step 2. Predict across 114 HLA-I alleles

Pass one complete source pool to [predict.py](step_02_hla_prediction/predict.py) to preserve its within-pool percentiles. The predictor accepts one peptide per line with no header or patient labels. Run each pool in a fresh output directory.
