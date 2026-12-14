# Biological logic | SNVs and indels | S0 Source preparation
# Summarize nonredundant protein hotspot groups with each resource's own numerator
# and denominator.
# Separate groups observed in both resources from those reaching 1% in both.
# Export the group associations so supporting transcript annotations remain traceable.

"""Distinguish cross-resource detection from recurrence in both resources."""

from pathlib import Path
import json
import pandas as pd
from openpyxl.styles import Font, PatternFill

# =============================================================================
# Parameters
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[5]
ROOT = PROJECT_ROOT / "02_publication_mainline/01_SNV_INDEL/05_cosmic_v104"
INPUT_FILE = ROOT / "02_output/17_nonredundant_hotspot_groups.tsv"
OUTPUT_DIR = ROOT / "03_review"
MIN_RECURRENCE = 0.01
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

groups = pd.read_csv(INPUT_FILE, sep="\t", keep_default_na=False)
assert groups.identity_group_id.is_unique
columns = [
    "identity_group_id",
    "display_label",
    "gene_symbol",
    "protein_change",
    "mutation_type",
    "n_protein_annotations",
    "n_positive_discovery_cosmic",
    "n_evaluable_discovery_cosmic",
    "frequency_discovery_cosmic",
    "n_positive_discovery_cbioportal",
    "n_evaluable_discovery_cbioportal",
    "frequency_discovery_cbioportal",
]
table = groups[columns].copy()
for source in ["cosmic", "cbioportal"]:
    n = pd.to_numeric(table["n_positive_discovery_" + source], errors="raise")
    N = pd.to_numeric(table["n_evaluable_discovery_" + source], errors="raise")
    frequency = pd.to_numeric(table["frequency_discovery_" + source], errors="raise")
    assert N.gt(0).all() and n.between(0, N).all()
    assert (n / N - frequency).abs().lt(1e-12).all()
    table[source + "_detected"] = n.gt(0)
    table[source + "_ge1pct"] = frequency.ge(MIN_RECURRENCE)
    table[source + "_n_over_N"] = n.astype(int).astype(str) + "/" + N.astype(int).astype(str)
    table[source + "_frequency_pct"] = frequency * 100

table["both_detected"] = table.cosmic_detected & table.cbioportal_detected
table["both_ge1pct"] = table.cosmic_ge1pct & table.cbioportal_ge1pct
table["either_ge1pct"] = table.cosmic_ge1pct | table.cbioportal_ge1pct
assert table.either_ge1pct.all()
assert table.both_ge1pct.eq(groups.group_discovery_support.eq("both")).all()
table["support_tier"] = "detected_in_one_resource_only"
table.loc[table.both_detected, "support_tier"] = "both_detected_only_one_ge1pct"
table.loc[table.both_ge1pct, "support_tier"] = "both_ge1pct"
table["frequency_definition"] = "unique_positive_patients/evaluable_patients_in_each_resource"
table["cBioPortal_scope"] = "11_studies_non_TCGA_assay_aware"
table["COSMIC_scope"] = "v104_clinical_WES_WGS_including_TCGA"
table = table.sort_values(
    ["support_tier", "frequency_discovery_cosmic", "display_label"], ascending=[True, False, True]
)
frames = {
    "All_hotspot_groups": table,
    "Both_detected": table.loc[table.both_detected],
    "Both_ge1pct": table.loc[table.both_ge1pct],
    "Additional_detected": table.loc[table.both_detected & ~table.both_ge1pct],
}
for name, frame in frames.items():
    frame.to_csv(OUTPUT_DIR / (name.lower() + "_frequencies.tsv"), sep="\t", index=False)
workbook = OUTPUT_DIR / "cross_resource_hotspot_frequencies.xlsx"
with pd.ExcelWriter(workbook, engine="openpyxl") as writer:
    for name, frame in frames.items():
        frame.to_excel(writer, sheet_name=name, index=False)
        sheet = writer.sheets[name]
        sheet.freeze_panes = "C2"
        sheet.auto_filter.ref = sheet.dimensions
        for cell in sheet[1]:
            cell.font = Font(name="Arial", bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="2166AC")
            sheet.column_dimensions[cell.column_letter].width = min(
                44, max(16, len(str(cell.value)) + 2)
            )
        for i, col in enumerate(frame.columns, 1):
            if col.startswith("frequency_discovery_"):
                for cells in sheet.iter_rows(min_row=2, min_col=i, max_col=i):
                    cells[0].number_format = "0.00%"
            elif col.endswith("_frequency_pct"):
                for cells in sheet.iter_rows(min_row=2, min_col=i, max_col=i):
                    cells[0].number_format = "0.00"
readback = pd.read_excel(workbook, sheet_name=None)
assert {k: len(v) for k, v in frames.items()} == {k: len(v) for k, v in readback.items()}
qc = {
    "status": "pass",
    "n_groups": len(table),
    "n_both_detected": int(table.both_detected.sum()),
    "n_both_ge1pct": int(table.both_ge1pct.sum()),
    "n_additional_detected": int((table.both_detected & ~table.both_ge1pct).sum()),
    "tier_counts": table.support_tier.value_counts().to_dict(),
    "workbook_readback": "pass",
    "sequence_membership_modified": False,
}
(ROOT / "00_qc/cross_resource_support_qc.json").write_text(json.dumps(qc, indent=2) + "\n")
print(json.dumps(qc, indent=2))
