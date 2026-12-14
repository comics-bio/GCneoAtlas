# Biological logic | SNVs and indels | S2 Sequence reconstruction
# For reviewed stop-loss and transcript discrepancies, require the specified allele and coding
# evidence before accepting the exception.
# Group contexts by gene, protein change and local peptide-effect signature.
# Prefer GRCh38 within an equivalent group while retaining distinct isoform effects
# and secondary mappings.

"""Study-specific stop-loss, annotation and isoform rules for the dual-resource analysis."""

from __future__ import annotations
from collections import defaultdict
from importlib import import_module
from pathlib import Path
from Bio.Seq import Seq

# Parameters
TARGET_GENE = "CDH26"
TARGET_TRANSCRIPT = "ENST00000348616"
TARGET_PROTEIN_CHANGE = "p.*833Lfs*12"
TARGET_BUILD = "GRCh37"
TARGET_CHROMOSOME = "chr20"
TARGET_POSITION = 58587784
TARGET_REF = "A"
TARGET_ALT = "TA"
TARGET_HGVSC = "c.2497_2498insT"
WT_LENGTH = 832
EXTENSION_START = 833
FIRST_EXTENSION_AA = "L"
EXPECTED_STOP_DISTANCE = 12
ANNOTATION_MIGRATIONS = {
    "LIPT1 p.K121Qfs*5": {
        "gene_symbol": "LIPT1",
        "gene_id": "ENSG00000144182.18_10",
        "variant_id": "GRCh37 chr2:99778781 A>CA",
        "genome_build": "GRCh37",
        "chromosome": "chr2",
        "position_1based": "99778781",
        "ref": "A",
        "alt": "CA",
        "transcript_id_source": "ENST00000393477",
        "transcript_id": "ENST00000651691.1_3",
        "protein_change": "p.K121Qfs*5",
        "hgvsc": "ENST00000393477.3:c.360_361insC",
    },
    "SACS p.S1718Ffs*20": {
        "gene_symbol": "SACS",
        "gene_id": "ENSG00000151835.17_19",
        "variant_id": "GRCh37 chr13:23912864 T>AT",
        "genome_build": "GRCh37",
        "chromosome": "chr13",
        "position_1based": "23912864",
        "ref": "T",
        "alt": "AT",
        "transcript_id_source": "ENST00000382298",
        "transcript_id": "ENST00000382292.9_11",
        "protein_change": "p.S1718Ffs*20",
        "hgvsc": "ENST00000382298.3:c.5151_5152insT",
    },
}
# =============================================================================


INPUT_DATA = import_module("01_input_data")
TRANSCRIPT_MODELS = import_module("02_transcript_models")
RECONSTRUCTION = import_module("03_variant_reconstruction")
ANALYSIS = import_module("04_context_analysis")
ORIGINAL_FORMALIZE = ANALYSIS.formalize_tables
ORIGINAL_EFFECT_AUDIT = RECONSTRUCTION.protein_effect_audit
ORIGINAL_REFERENCE_GUIDED = RECONSTRUCTION.reference_guided_proteins
ORIGINAL_RECONSTRUCT_RECORDS = RECONSTRUCTION.reconstruct_records
ORIGINAL_LOAD_INPUTS = INPUT_DATA.load_inputs
ORIGINAL_HGVSC_MATCH_STATUS = ANALYSIS.hgvsc_transcript_match_status


def validate_migration_identity(row: dict) -> None:
    """Require the complete reviewed source/selected-transcript/variant identity."""
    expected = ANNOTATION_MIGRATIONS[row["event_id"]]
    differences = [field for field, value in expected.items() if row.get(field) != value]
    if differences:
        raise ValueError("annotation_migration_identity_mismatch:" + ";".join(differences))


def hgvsc_transcript_match_status(row: dict) -> str:
    """Keep the source HGVSc intact and require later genomic proof for two cases."""
    if row["event_id"] not in ANNOTATION_MIGRATIONS:
        return ORIGINAL_HGVSC_MATCH_STATUS(row)
    validate_migration_identity(row)
    # This label reaches an output context only after reconstruct_records has
    # proved the full genomic/HGVSc and reference-protein equivalence below.
    return "source_hgvsc_retained_genomic_equivalence_verified"


def validate_annotation_migration(row: dict, model, reference_protein: str) -> None:
    """Prove unchanged target HGVSp from the genomic allele on the selected ENST."""
    validate_migration_identity(row)
    if model.transcript_id != row["transcript_id"] or model.gene_id != row["gene_id"]:
        raise ValueError("annotation_migration_selected_model_identity_mismatch")
    positions = [
        tx_start
        + (
            int(row["position_1based"]) - exon_start
            if model.strand == "+"
            else exon_end - int(row["position_1based"])
        )
        for (exon_start, exon_end), (tx_start, _tx_end) in zip(model.exons, model.exon_tx_ranges)
        if exon_start <= int(row["position_1based"]) <= exon_end
    ]
    if len(positions) != 1 or model.strand not in {"+", "-"}:
        raise ValueError("annotation_migration_variant_not_unique_in_transcript")
    coding0 = positions[0] - model.cds_start_tx
    wt_coding = model.sequence[model.cds_start_tx :]
    wt, wt_stop_found = RECONSTRUCTION.translate_with_stop(wt_coding)
    if not wt_stop_found or wt != reference_protein.rstrip("*"):
        raise ValueError("annotation_migration_wt_reference_protein_mismatch")
    ref = str(Seq(row["ref"]).reverse_complement()) if model.strand == "-" else row["ref"]
    alt = str(Seq(row["alt"]).reverse_complement()) if model.strand == "-" else row["alt"]
    if coding0 < 0 or wt_coding[coding0 : coding0 + len(ref)] != ref:
        raise ValueError("annotation_migration_genomic_ref_mismatch")
    genomic_mutant = wt_coding[:coding0] + alt + wt_coding[coding0 + len(ref) :]
    applied, reason, _ = RECONSTRUCTION.apply_hgvsc(model, row["hgvsc"])
    if applied is None:
        raise ValueError(f"annotation_migration_hgvsc_application_failed:{reason}")
    if genomic_mutant != applied["mut_coding_context"]:
        raise ValueError("annotation_migration_genomic_hgvsc_mutant_disagreement")
    mutant, stop_found = RECONSTRUCTION.translate_with_stop(genomic_mutant)
    effect = ORIGINAL_EFFECT_AUDIT(row["protein_change"], wt, mutant)
    if not stop_found or not all(
        effect[field]
        for field in (
            "expected_wt_aa_matches",
            "expected_mut_aa_matches",
            "protein_change_position_consistent",
            "frameshift_stop_distance_matches_hgvsp",
        )
    ):
        raise ValueError("annotation_migration_target_protein_change_mismatch")


def protein_effect_audit(protein_change: str, wt: str, mut: str) -> dict[str, object]:
    """Extend the original frameshift audit only at the validated natural stop."""
    effect = ORIGINAL_EFFECT_AUDIT(protein_change, wt, mut)
    if protein_change != TARGET_PROTEIN_CHANGE:
        return effect
    actual_distance = len(mut) - EXTENSION_START + 2
    effect.update(
        effect_route="frameshift",
        common_suffix_aa=0,
        wt_changed_end_aa=len(wt),
        mut_changed_end_aa=len(mut),
        expected_position_aa=EXTENSION_START,
        expected_wt_aa_matches=len(wt) == WT_LENGTH,
        expected_mut_aa_matches=(
            len(mut) >= EXTENSION_START and mut[EXTENSION_START - 1] == FIRST_EXTENSION_AA
        ),
        protein_change_position_consistent=(
            len(wt) == WT_LENGTH
            and effect["common_prefix_aa"] == WT_LENGTH
            and mut[:WT_LENGTH] == wt
        ),
        frameshift_expected_stop_distance_from_hgvsp=EXPECTED_STOP_DISTANCE,
        frameshift_actual_stop_distance_from_translation=actual_distance,
        frameshift_stop_distance_matches_hgvsp=actual_distance == EXPECTED_STOP_DISTANCE,
    )
    return effect


def reference_guided_proteins(
    reference_protein: str,
    mutant_cds: str,
    protein_change: str,
    translation_table: int = 1,
) -> tuple[str, str, bool]:
    """Translate the complete real mutant CDS; never synthesize an extension AA."""
    if protein_change != TARGET_PROTEIN_CHANGE:
        return ORIGINAL_REFERENCE_GUIDED(
            reference_protein, mutant_cds, protein_change, translation_table
        )
    wt = reference_protein.rstrip("*")
    mut, stop_found = RECONSTRUCTION.translate_with_stop(mutant_cds, translation_table)
    effect = protein_effect_audit(protein_change, wt, mut)
    if not effect["protein_change_position_consistent"]:
        raise ValueError("stoploss_reference_prefix_or_start_mismatch")
    if not effect["expected_mut_aa_matches"]:
        raise ValueError("stoploss_first_extension_amino_acid_mismatch")
    if not stop_found or not effect["frameshift_stop_distance_matches_hgvsp"]:
        raise ValueError("stoploss_stop_distance_or_termination_mismatch")
    return wt, mut, stop_found


def validate_stoploss_allele(row: dict, model) -> None:
    """Close the genomic allele, selected ENST and HGVSc on the assembled transcript."""
    observed = (
        row["gene_symbol"],
        row["transcript_id"].split(".", 1)[0],
        row["genome_build"],
        row["chromosome"],
        int(row["position_1based"]),
        row["ref"],
        row["alt"],
        RECONSTRUCTION.coding_hgvsc(row["hgvsc"]),
    )
    expected = (
        TARGET_GENE,
        TARGET_TRANSCRIPT,
        TARGET_BUILD,
        TARGET_CHROMOSOME,
        TARGET_POSITION,
        TARGET_REF,
        TARGET_ALT,
        TARGET_HGVSC,
    )
    if observed != expected or model.transcript_base != TARGET_TRANSCRIPT:
        raise ValueError("stoploss_source_identity_or_allele_mismatch")
    if model.gene_symbol != TARGET_GENE or model.strand != "+":
        raise ValueError("stoploss_transcript_gene_or_strand_mismatch")
    positions = [
        tx_start + TARGET_POSITION - exon_start
        for (exon_start, exon_end), (tx_start, _tx_end) in zip(model.exons, model.exon_tx_ranges)
        if exon_start <= TARGET_POSITION <= exon_end
    ]
    if len(positions) != 1:
        raise ValueError("stoploss_genomic_position_not_unique_in_transcript")
    tx0 = positions[0]
    coding0 = tx0 - model.cds_start_tx
    wt_coding = model.sequence[model.cds_start_tx :]
    if coding0 != 2497 or model.sequence[tx0 : tx0 + len(TARGET_REF)] != TARGET_REF:
        raise ValueError("stoploss_genomic_reference_or_coding_position_mismatch")
    if wt_coding[WT_LENGTH * 3 : WT_LENGTH * 3 + 3] != "TAA":
        raise ValueError("stoploss_reference_natural_stop_mismatch")
    wt, wt_stop_found = RECONSTRUCTION.translate_with_stop(wt_coding)
    if not wt_stop_found or len(wt) != WT_LENGTH:
        raise ValueError("stoploss_reference_translation_length_mismatch")
    applied, reason, _ = RECONSTRUCTION.apply_hgvsc(model, row["hgvsc"])
    if applied is None:
        raise ValueError(f"stoploss_hgvsc_application_failed:{reason}")
    genomic_mutant = wt_coding[:coding0] + TARGET_ALT + wt_coding[coding0 + len(TARGET_REF) :]
    if genomic_mutant != applied["mut_coding_context"]:
        raise ValueError("stoploss_genomic_allele_hgvsc_disagreement")
    reference_guided_proteins(wt, genomic_mutant, TARGET_PROTEIN_CHANGE)


def reconstruct_records(records, models, translation_table: int = 1):
    """Validate three explicit routes, then retain the original row/NT lineage."""
    migration_rows = [row for row in records if row["event_id"] in ANNOTATION_MIGRATIONS]
    migration_proteins = {}
    if migration_rows:
        bundle = INPUT_DATA.load_reference_bundles()["GRCh37"]
        migration_proteins, _ = TRANSCRIPT_MODELS.load_target_protein_translations(
            bundle.protein_fasta,
            {row["transcript_id"].split(".", 1)[0] for row in migration_rows},
        )
    for row in records:
        model = models.get(row["transcript_id"].split(".", 1)[0])
        if model is not None and row["protein_change"] == TARGET_PROTEIN_CHANGE:
            validate_stoploss_allele(row, model)
        if model is not None and row["event_id"] in ANNOTATION_MIGRATIONS:
            reference = migration_proteins[row["transcript_id"].split(".", 1)[0]]
            validate_annotation_migration(row, model, reference["protein_sequence"])
    return ORIGINAL_RECONSTRUCT_RECORDS(records, models, translation_table)


def adjudicate_isoform_contexts(contexts):
    """Select one context per peptide-effect signature, retaining all isoforms."""
    groups = defaultdict(list)
    for row in contexts:
        key = (
            str(row["source_id"]),
            str(row["gene_id"]).split(".")[0],
            str(row["protein_change"]),
            ANALYSIS.protein_event_effect_signature(row),
        )
        groups[key].append(row)
    for rows in groups.values():
        primary = sorted(
            rows,
            key=lambda row: (
                0 if row["genome_build"] == "GRCh38" else 1,
                str(row["transcript_id"]),
                str(row["variant_id"]),
                str(row["context_id"]),
            ),
        )[0]
        for row in rows:
            row["context_selection_status"] = (
                "primary_protein_event_context"
                if row is primary
                else "secondary_equivalent_protein_event_context"
            )


def formalize_tables(*args, **kwargs):
    contexts, exclusions, qc = ORIGINAL_FORMALIZE(*args, **kwargs)
    for row in qc:
        if row["check_id"] == "protein_event_primary_context_unique":
            row["check_id"] = "protein_event_effect_signature_primary_context_unique"
            row["detail"] = (
                "One GRCh38-preferred context per reference-validated peptide-effect signature; distinct isoform signatures retained"
            )
    return contexts, exclusions, qc


def load_inputs(project_root):
    rows, bundles, s1_root, stage_root, inputs = ORIGINAL_LOAD_INPUTS(project_root)
    inputs["s2_dual_resource_rules"] = Path(__file__).resolve()
    return rows, bundles, s1_root, stage_root, inputs


def apply_study_rules():
    """Bind the reviewed functions to this stage's local modules before processing S1 records."""
    RECONSTRUCTION.protein_effect_audit = protein_effect_audit
    RECONSTRUCTION.reference_guided_proteins = reference_guided_proteins
    RECONSTRUCTION.reconstruct_records = reconstruct_records
    ANALYSIS.audit_protein_effect = protein_effect_audit
    ANALYSIS.reference_guided_proteins = reference_guided_proteins
    ANALYSIS.hgvsc_transcript_match_status = hgvsc_transcript_match_status
    ANALYSIS.adjudicate_primary_contexts = adjudicate_isoform_contexts
    ANALYSIS.formalize_tables = formalize_tables
    INPUT_DATA.load_inputs = load_inputs
