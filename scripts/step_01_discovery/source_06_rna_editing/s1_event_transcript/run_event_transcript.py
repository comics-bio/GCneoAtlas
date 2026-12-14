#!/usr/bin/env python3
# Biological logic | RNA editing | S1 Event and transcript interpretation
# Derive shared sites from the paired S0 calls and patient roster, then project the qualifying
# A-to-I subset onto coding transcripts.
# Require a validated missense effect and expression in at least one carrier.
# Keep the ≥50% recurrent-expression annotation separate from admission.

"""Run Editing S1 transcript projection, expression annotation and formal QC."""

from __future__ import annotations

from pathlib import Path
import importlib
import json
import os
import sys
import time
from datetime import datetime, timezone


# =============================================================================
# Parameters
# =============================================================================
STAGE_ID = "S1"
SOURCE_ID = "Editing"
S0_ROOT_REL = Path("02_publication_mainline/04_editing/02_output/00_event_frequency")
OUTPUT_ROOT_REL = Path("02_publication_mainline/04_editing/02_output/01_event_transcript")
EXPRESSION_MIN_TPM = 1.0
RECURRENT_FRACTION = 0.50
DEFAULT_GENCODE_GTF = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.primary_assembly.annotation.gtf"
)
DEFAULT_GRCH38_FASTA = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/GRCh38.primary_assembly.genome.fa"
)
DEFAULT_GENCODE_PROTEIN_FASTA = Path(
    "/opt/gcneo/data/refdata/gencode_ref_v49/gencode.v49.pc_translations.fa"
)
DEFAULT_RSEM_ROOT = Path("/opt/gcneo/data/RSEM_matrix/COmics")
DEFAULT_SUBCELLULAR_LOCATION_TSV = Path(
    "/opt/gcneo/data/refdata/Uniprot/uniprotkb_human_reviewed_subcellular_location.tsv"
)
# =============================================================================


STAGE_CODE_ROOT = Path(__file__).resolve().parent
SOURCE_CODE_ROOT = STAGE_CODE_ROOT.parent
DEFAULT_PROJECT_ROOT = STAGE_CODE_ROOT.parents[3]
PROJECT_ROOT = Path(os.environ.get("EDITING_PROJECT_ROOT", str(DEFAULT_PROJECT_ROOT))).resolve()
if str(SOURCE_CODE_ROOT) not in sys.path:
    sys.path.insert(0, str(SOURCE_CODE_ROOT))


def _load_local(filename: str, module_name: str):
    module = importlib.import_module(module_name)
    if Path(module.__file__).resolve() != (STAGE_CODE_ROOT / filename).resolve():
        raise ImportError(f"Loaded unexpected Editing S1 module for {filename}")
    return module


INPUT = _load_local("01_input_admission.py", "s1_event_transcript.01_input_admission")
MODELS = _load_local("02_transcript_models.py", "s1_event_transcript.02_transcript_models")
PROJECTION = _load_local("03_event_projection.py", "s1_event_transcript.03_event_projection")
EXPRESSION = _load_local("04_expression.py", "s1_event_transcript.04_expression")
ANALYSIS = _load_local("05_event_analysis.py", "s1_event_transcript.05_event_analysis")
STAGE_OUTPUT = _load_local("06_stage_output.py", "s1_event_transcript.06_stage_output")


EVENT_TRANSCRIPT_COLUMNS = STAGE_OUTPUT.EVENT_TRANSCRIPT_COLUMNS
TRANSCRIPT_AUDIT_COLUMNS = STAGE_OUTPUT.TRANSCRIPT_AUDIT_COLUMNS
EVENT_SITE_MAP_COLUMNS = STAGE_OUTPUT.EVENT_SITE_MAP_COLUMNS
QC_COLUMNS = STAGE_OUTPUT.QC_COLUMNS
MODEL_AUDIT_COLUMNS = STAGE_OUTPUT.MODEL_AUDIT_COLUMNS
EVENT_LOCATION_COLUMNS = STAGE_OUTPUT.EVENT_LOCATION_COLUMNS

# Compatibility exports used by source-specific biological tests and S2.
TranscriptModel = MODELS.TranscriptModel
canonical_grch38_contig = MODELS.canonical_grch38_contig
load_transcript_models = MODELS.load_transcript_models
reverse_complement = MODELS.reverse_complement
translate_nt = MODELS.translate_nt
editing_class = PROJECTION.editing_class
format_event_id = PROJECTION.format_event_id
project_event_to_cds = PROJECTION.project_event_to_cds
load_rsem_tpm = EXPRESSION.load_rsem_tpm
build_rsem_tpm_index = EXPRESSION.build_rsem_tpm_index
resolve_rsem_tpm = EXPRESSION.resolve_rsem_tpm
read_tsv = INPUT.read_tsv
write_tsv_atomic = STAGE_OUTPUT.write_tsv_atomic


def _environment_path(key: str, default: Path) -> Path:
    return Path(os.environ.get(key, str(default)))


def _required_file(path: Path, label: str) -> Path:
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing or empty {label}: {path}")
    return path


def input_paths(
    s0_root: Path,
    gtf: Path,
    fasta_path: Path,
    protein_fasta_path: Path,
    localization_path: Path,
) -> dict[str, Path]:
    """Return the stable S1 biological and frozen-reference input set."""
    return {
        "s0_frequency": s0_root / "01_editing_site_frequency.tsv",
        "s0_membership": s0_root / "02_editing_site_membership.tsv",
        "s0_carriers": s0_root / "05_editing_site_carrier_map.tsv",
        "s0_source_master": s0_root / "07_source_record_master.tsv",
        "s0_done": s0_root / ".done",
        "s0_output_manifest": s0_root / "logs" / "05_output_manifest.tsv",
        "gencode_gtf": gtf,
        "grch38_fasta": fasta_path,
        "grch38_fasta_index": Path(str(fasta_path) + ".fai"),
        "gencode_protein_fasta": protein_fasta_path,
        "subcellular_location_annotation": localization_path,
    }


def main() -> int:
    started = time.time()
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + (f"_editing_s1_{os.getpid()}")
    paired_s0 = os.environ.get("EDITING_PAIRED_S0_DIR")
    paired_stage_root = os.environ.get("EDITING_S1_OUTPUT_ROOT")
    if paired_s0 and not paired_stage_root:
        raise ValueError("Paired S1 requires an explicit EDITING_S1_OUTPUT_ROOT")
    stage_root = Path(paired_stage_root or PROJECT_ROOT / OUTPUT_ROOT_REL).resolve()
    gtf = _required_file(
        _environment_path("EDITING_GENCODE_GTF", DEFAULT_GENCODE_GTF),
        "GENCODE v49 GTF",
    )
    fasta_path = _required_file(
        _environment_path("EDITING_GRCH38_FASTA", DEFAULT_GRCH38_FASTA),
        "GRCh38 FASTA",
    )
    _required_file(Path(str(fasta_path) + ".fai"), "GRCh38 FASTA index")
    protein_fasta_path = _required_file(
        _environment_path("EDITING_GENCODE_PROTEIN_FASTA", DEFAULT_GENCODE_PROTEIN_FASTA),
        "GENCODE v49 protein FASTA",
    )
    localization_path = _required_file(
        _environment_path(
            "EDITING_SUBCELLULAR_LOCATION_TSV",
            DEFAULT_SUBCELLULAR_LOCATION_TSV,
        ),
        "reviewed-human subcellular-location TSV",
    )
    s0_root = PROJECT_ROOT / S0_ROOT_REL
    inputs = input_paths(
        s0_root,
        gtf,
        fasta_path,
        protein_fasta_path,
        localization_path,
    )
    required_s0 = {
        "site_frequency": inputs["s0_frequency"],
        "site_membership": inputs["s0_membership"],
        "site_carrier_map": inputs["s0_carriers"],
        "source_record_master": inputs["s0_source_master"],
    }
    staging_root = STAGE_OUTPUT.create_staging_root(stage_root, run_id)
    STAGE_OUTPUT.start_stage(staging_root, run_id)
    try:
        recurrence = None
        if paired_s0:
            manifest = os.environ.get("EDITING_PAIRED_MANIFEST")
            cohort = os.environ.get("EDITING_COHORT_ID")
            if not manifest or not cohort:
                raise ValueError("Paired S1 requires EDITING_PAIRED_MANIFEST and EDITING_COHORT_ID")
            paired_root = Path(paired_s0)
            manifest_path = _required_file(Path(manifest), "paired patient manifest")
            recurrence, relations, rsem_root = INPUT.prepare_paired_s0(
                paired_root,
                manifest_path,
                cohort,
                format_event_id,
            )
            inputs = {key: value for key, value in inputs.items() if not key.startswith("s0_")}
            inputs.update(
                paired_manifest=manifest_path,
                paired_S0_calls=paired_root / "patient_sites.tsv.gz",
                paired_S0_qc=paired_root / "sample_pair_qc.tsv",
                paired_gene_mapping=paired_root / "coding_annotation_genes.tsv",
            )
        else:
            rsem_root = _environment_path("EDITING_RSEM_ROOT", DEFAULT_RSEM_ROOT)
            if not rsem_root.is_dir():
                raise NotADirectoryError(f"Missing Editing RSEM root: {rsem_root}")
            INPUT.validate_s0_completion(s0_root, PROJECT_ROOT, required_s0)
            relations = tuple(read_tsv(path) for path in required_s0.values())
        localization_rows = read_tsv(inputs["subcellular_location_annotation"])
        expression_min = EXPRESSION_MIN_TPM
        recurrent_fraction = RECURRENT_FRACTION
        if expression_min < 0 or not 0 < recurrent_fraction <= 1:
            raise ValueError("Invalid Editing expression thresholds")

        admitted = INPUT.prepare_s0_inputs(*relations, allow_empty=bool(paired_s0))
        sites = {
            (
                str(row.get("Gene.gencodeV49") or row.get("gene_symbol")),
                canonical_grch38_contig(row["chromosome"]),
                int(row["position_1based"]),
            )
            for row in admitted["representative"].values()
        }
        models, model_audit = [], []
        if sites:
            try:
                import pysam
            except ImportError as error:
                raise RuntimeError("pysam is required for Editing S1") from error
            with pysam.FastaFile(str(fasta_path)) as fasta:
                models, model_audit = load_transcript_models(
                    gtf, sites, fasta.fetch, protein_fasta_path
                )
        tables = ANALYSIS.build_s1_tables(
            admitted,
            models,
            model_audit,
            localization_rows,
            rsem_root,
            expression_min,
            recurrent_fraction,
            MODEL_AUDIT_COLUMNS,
            allow_empty=bool(paired_s0),
        )
        rsem_samples = tables.pop("rsem_samples")
        columns = {
            "event_transcript": EVENT_TRANSCRIPT_COLUMNS,
            "transcript_audit": TRANSCRIPT_AUDIT_COLUMNS,
            "event_site_map": EVENT_SITE_MAP_COLUMNS,
            "s1_qc": QC_COLUMNS,
            "transcript_model_audit": MODEL_AUDIT_COLUMNS,
            "event_subcellular_location": EVENT_LOCATION_COLUMNS,
        }
        STAGE_OUTPUT.validate_output_tables(tables, columns)
        staging_outputs = STAGE_OUTPUT.output_paths(staging_root)
        final_outputs = STAGE_OUTPUT.output_paths(stage_root)
        expected_rows = {name: len(tables[name]) for name in staging_outputs}
        if recurrence is not None:
            name = "07_editing_site_recurrence.tsv"
            expected_rows["site_recurrence"] = len(recurrence)
            staging_outputs["site_recurrence"] = staging_root / name
            final_outputs["site_recurrence"] = stage_root / name
            recurrence.to_csv(staging_outputs["site_recurrence"], sep="\t", index=False)
        for artifact_id in (
            "event_transcript",
            "transcript_audit",
            "event_site_map",
            "s1_qc",
            "transcript_model_audit",
            "event_subcellular_location",
        ):
            write_tsv_atomic(
                staging_outputs[artifact_id],
                tables[artifact_id],
                columns[artifact_id],
            )

        inputs.update(
            {
                f"rsem_{sample}": EXPRESSION.rsem_path_for_sample(sample, rsem_root)
                for sample in rsem_samples
            }
        )
        included_sites = admitted["included_sites"]
        passed_sites = {str(row["editing_site_id"]) for row in tables["event_transcript"]}
        failed_sites = included_sites - passed_sites
        STAGE_OUTPUT.write_stage_evidence(
            project_root=PROJECT_ROOT,
            staging_root=staging_root,
            final_stage_root=stage_root,
            run_id=run_id,
            started_at_epoch=started,
            input_paths=inputs,
            staging_output_paths=staging_outputs,
            expected_rows=expected_rows,
            final_output_paths=final_outputs,
            counts={
                "n_input": len(included_sites),
                "n_pass": len(passed_sites),
                "n_fail": len(failed_sites),
                "n_event_transcript_relations": len(tables["event_transcript"]),
                "n_event_localization_rows": len(tables["event_subcellular_location"]),
                "n_unique_events": len({row["event_id"] for row in tables["event_transcript"]}),
            },
            count_flow=[
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_order": order,
                    "step_id": step_id,
                    "record_count": count,
                }
                for order, step_id, count in (
                    (
                        1,
                        "shared_a_to_i_sites" if paired_s0 else "s0_frequency_admitted_sites",
                        len(included_sites),
                    ),
                    (2, "sites_with_formal_event", len(passed_sites)),
                    (3, "sites_without_formal_event", len(failed_sites)),
                    (
                        4,
                        "formal_event_transcript_relations",
                        len(tables["event_transcript"]),
                    ),
                    (
                        5,
                        "explicit_transcript_audit_rows",
                        len(tables["transcript_audit"]),
                    ),
                    (
                        6,
                        "event_gene_localization_rows",
                        len(tables["event_subcellular_location"]),
                    ),
                )
            ],
            warnings=[
                {
                    "run_id": run_id,
                    "source_id": SOURCE_ID,
                    "stage_id": STAGE_ID,
                    "step_id": "transcript_projection",
                    "warning_code": "site_to_event_one_to_many",
                    "warning_message": (
                        "one recurrent editing site may generate multiple "
                        "transcript-specific formal events; the explicit map is retained"
                    ),
                }
            ],
        )
        STAGE_OUTPUT.validate_staging_package(staging_root)
        STAGE_OUTPUT.publish_staging_directory(staging_root, stage_root, run_id)
    except BaseException as error:
        if staging_root.exists():
            STAGE_OUTPUT.fail_stage(staging_root, run_id, error)
        raise

    print(
        json.dumps(
            {
                "run_id": run_id,
                "status": "complete",
                "models": len(model_audit),
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
