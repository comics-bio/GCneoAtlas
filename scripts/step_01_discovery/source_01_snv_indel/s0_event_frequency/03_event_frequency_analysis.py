# Biological logic | SNVs and indels | S0 Event frequency
# Convert COSMIC and cBioPortal alleles to minimal, build-specific variants while retaining
# source HGVS and transcript fields.
# An annotation can share its protein event with another genomic allele.
# Preserve both variant identifiers and source locators for that case.

"""Map the COSMIC and cBioPortal source rows to the common variant schema."""

from importlib import import_module

BIOLOGY = import_module("02_biological_keys")

classify_variant_type = BIOLOGY.classify_variant_type

format_snv_indel_event_id = BIOLOGY.format_snv_indel_event_id

format_variant_id = BIOLOGY.format_variant_id

normalize_chromosome = BIOLOGY.normalize_chromosome

normalize_minimal_variant = BIOLOGY.normalize_minimal_variant

normalize_protein_change = BIOLOGY.normalize_protein_change

CARRIER_COLUMNS = (
    "source_id",
    "variant_id",
    "source_gene_symbol",
    "source_event_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "cohort_id",
    "source_database",
    "patient_id",
    "sample_id",
    "carrier_counting_id",
    "source_record_locator",
    "source_record_count",
)

EVENT_FREQUENCY_COLUMNS = (
    "source_id",
    "source_gene_symbols",
    "source_event_ids",
    "gene_id",
    "gene_symbol",
    "gene_identity_statuses",
    "event_id",
    "protein_change",
    "cohort_id",
    "n_positive",
    "n_evaluable",
    "frequency",
    "frequency_level",
    "counting_unit",
    "deduplication_key",
    "denominator_definition",
)

EXCLUSION_COLUMNS = (
    "source_id",
    "source_record_locator",
    "failed_step",
    "qc_reason",
    "source_database",
    "cohort_id",
    "source_gene_symbol",
    "gene_id",
    "gene_symbol",
    "gene_identity_status",
    "protein_change",
    "variant_consequence",
)

SOURCE_MAP_COLUMNS = (
    "source_id",
    "source_record_locator",
    "source_database",
    "cohort_id",
    "source_gene_symbol",
    "source_event_id",
    "variant_id",
    "gene_id",
    "gene_symbol",
    "gene_identity_source",
    "gene_identity_status",
    "event_id",
    "protein_change",
    "transcript_symbol",
    "transcript_id",
    "transcript_id_source",
    "transcript_selection",
    "hgvsc",
    "hgvsp",
    "source_record_count",
)


def truthy(value: object) -> bool:
    return str(value or "").strip().lower() in {"1", "true", "yes", "pass"}


def first_nonblank(row: dict[str, str], fields: tuple[str, ...]) -> str:
    for field in fields:
        value = row.get(field, "").strip()
        if value:
            return value
    return ""


def normalize_source_alleles(ref: object, alt: object) -> tuple[str, str]:
    """Map a provider's single blank indel allele to an explicit readable dash."""
    ref_text = str(ref or "").strip()
    alt_text = str(alt or "").strip()
    if not ref_text and not alt_text:
        raise ValueError("Both source REF and ALT alleles are blank")
    return ref_text or "-", alt_text or "-"


def classify_snv_indel_source(ref: str, alt: str) -> tuple[str, str]:
    """Classify the approved source bucket while retaining substitution granularity."""
    try:
        source_id = classify_variant_type(ref, alt)
    except ValueError:
        if ref != "-" and alt != "-" and len(ref) == len(alt) and len(ref) > 1:
            return "SNV", "multi_nucleotide_substitution"
        raise
    subtype = "single_nucleotide_substitution" if source_id == "SNV" else "insertion_deletion"
    return source_id, subtype


def source_record_locator(database: str, row: dict[str, str]) -> str:
    """Build a provider-field locator independent of mutable file row order."""
    if database == "COSMIC":
        values = (
            database,
            row.get("COSMIC_SAMPLE_ID", ""),
            first_nonblank(row, ("GENOMIC_MUTATION_ID", "HGVSG", "MUTATION_ID")),
            row.get("TRANSCRIPT_ACCESSION", ""),
            first_nonblank(row, ("MUTATION_AA", "HGVSP")),
        )
    elif database == "cBioPortal":
        values = (
            database,
            row.get("study_id", ""),
            row.get("global_patient_id", ""),
            row.get("event_id", ""),
            row.get("Transcript_ID", ""),
            first_nonblank(row, ("HGVSp_Short", "protein_change")),
        )
    else:
        raise ValueError(f"Unsupported source database: {database}")
    if any(not str(value).strip() for value in values[:3]):
        raise ValueError("Incomplete stable source locator core fields")
    return "|".join(str(value).strip() for value in values)


def adapt_record(spec: dict[str, str], row: dict[str, str]) -> dict[str, object]:
    """Map the two study source schemas to one canonical gene-event record."""
    database = spec["source_database"]
    if database == "COSMIC":
        chromosome = row.get("CHROMOSOME", "")
        position = row.get("GENOME_START", "")
        ref = row.get("GENOMIC_WT_ALLELE", "")
        alt = row.get("GENOMIC_MUT_ALLELE", "")
        gene = row.get("GENE_SYMBOL", "")
        protein = first_nonblank(row, ("MUTATION_AA", "HGVSP"))
        transcript = row.get("TRANSCRIPT_ACCESSION", "")
        consequence = first_nonblank(row, ("consequence_class", "MUTATION_DESCRIPTION"))
        patient = ""
        sample = row.get("COSMIC_SAMPLE_ID", "")
        carrier = sample
        cohort = spec["cohort_id"] if spec["cohort_id"] != "from_record" else row.get("cohort", "")
        included = truthy(row.get("analysis_included", ""))
        hgvsc = row.get("HGVSC", "") or row.get("MUTATION_CDS", "")
        hgvsp = row.get("HGVSP", "") or row.get("MUTATION_AA", "")
    elif database == "cBioPortal":
        chromosome = row.get("Chromosome", "")
        position = row.get("Start_Position", "")
        ref = row.get("Reference_Allele", "")
        alt = row.get("Tumor_Seq_Allele2", "")
        gene = row.get("Hugo_Symbol", "")
        protein = first_nonblank(row, ("protein_change", "HGVSp_Short", "HGVSp"))
        transcript = row.get("Transcript_ID", "")
        consequence = row.get("Variant_Classification", "")
        patient = row.get("global_patient_id", "")
        sample = row.get("global_sample_id", "")
        carrier = patient or sample
        cohort = spec["cohort_id"] if spec["cohort_id"] != "from_record" else row.get("cohort", "")
        included = truthy(row.get("analysis_included", ""))
        hgvsc = row.get("HGVSc", "")
        hgvsp = row.get("HGVSp", "") or row.get("HGVSp_Short", "")
    else:
        raise ValueError(f"Unsupported source database: {database}")

    source_ref, source_alt = normalize_source_alleles(ref, alt)
    normalized_position, normalized_ref, normalized_alt = normalize_minimal_variant(
        position, source_ref, source_alt
    )
    source_id, variant_subtype = classify_snv_indel_source(normalized_ref, normalized_alt)
    variant_type = source_id
    protein_change = normalize_protein_change(protein)
    return {
        "source_id": source_id,
        "source_database": database,
        "genome_build": spec["genome_build"],
        "chromosome": normalize_chromosome(chromosome),
        "position_1based": normalized_position,
        "ref": normalized_ref,
        "alt": normalized_alt,
        "variant_type": variant_type,
        "variant_subtype": variant_subtype,
        "variant_id": format_variant_id(
            spec["genome_build"],
            chromosome,
            normalized_position,
            normalized_ref,
            normalized_alt,
        ),
        "source_gene_symbol": gene.strip().upper(),
        "source_event_id": format_snv_indel_event_id(gene, protein_change),
        "gene_id": "",
        "gene_symbol": gene.strip().upper(),
        "gene_identity_source": "source_record",
        "gene_identity_status": "not_yet_resolved",
        "protein_change": protein_change,
        "event_id": format_snv_indel_event_id(gene, protein_change),
        "variant_consequence": consequence.strip(),
        "transcript_id_source": transcript.strip(),
        "hgvsc": hgvsc.strip(),
        "hgvsp": hgvsp.strip(),
        "patient_id": patient.strip(),
        "sample_id": sample.strip(),
        "carrier_counting_id": carrier.strip(),
        "cohort_id": cohort.strip(),
        "source_record_locator": source_record_locator(database, row),
        "analysis_included": included,
    }
