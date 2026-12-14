# Biological logic | Retained introns | Isoform admission
# Keep the actual retained isoform as the unit of expression.
# Require median tumor TPM >1 among that event's positive patients, including zeros, and an
# allowed GTEx class I–IV.
# Peptides must cover a codon contributed by retained intron bases.
# An unresolved competing protein origin prevents admission.

"""Retained intron inclusion criteria shared by transcript and peptide stages."""

PARAMETERS = {
    "positive_patient_Tumor_median_TPM_exclusive": "1",
    "Tumor_expression_population": "RI_event_positive_patients_pooled_across_studies_including_zeros",
    "required_gene_type": "protein_coding",
    "GTEx_allowed_classes": "Class I;Class II;Class III;Class IV",
    "GTEx_unknown_policy": "exclude",
    "GTEx_rule_version": "GTEx_V11_GENCODE_v47_tier_contract_v2.0",
    "RI_structure_rule": "exact_exon1_intron_exon2_outer_boundaries",
    "ORF_rule": "own_annotated_CDS_direct_or_identical_complete_spliced_CDS_path",
    "reference_match_policy": "UniProt_canonical_additional_only_allow_same_RI_origin_exclude_other_or_unresolved_loci",
    "peptide_region_rule": "codons_overlapping_RI_nucleotides_from_selected_translation_start",
    "peptide_lengths_aa": "8;9;10;11",
    "paired_WT_peptide_subtraction": "false",
    "GENCODE_peptide_exclusion": "false",
}
