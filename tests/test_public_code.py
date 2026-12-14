# Biological logic | Workflow tests
# Test the discovery stage order, dual-resource recurrence, isoform selection, strand-aware
# editing, RI carrier expression and exact HLA-I peptide identity.
# Exercise ties, score cutoffs and missingness on synthetic inputs.
# Mocked predictor calls verify interfaces and cannot establish native model performance.

"""Data-free workflow checks. These tests never invoke a native predictor."""

from pathlib import Path
from io import StringIO
import os
import runpy
import subprocess
import sys
import unittest
from unittest.mock import patch, Mock

import numpy as np
import pandas as pd

# Parameters
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.step_02_hla_prediction import predict as model  # noqa: E402 - use checkout
from scripts.step_01_discovery.shared import discovery  # noqa: E402 - use checkout
from scripts.step_01_discovery.shared.transcript_expression import load_transcript_expression  # noqa: E402

DISCOVERY = ROOT / "scripts/step_01_discovery"
BRANCHES = (
    "source_01_snv_indel",
    "source_02_gene_fusion",
    "source_03_neojunction",
    "source_04_intron_retention",
    "source_05_annotated_splice_junction",
    "source_06_rna_editing",
    "source_07_taa_isoform",
)
EDITING = ROOT / "scripts/step_01_discovery/source_06_rna_editing"


class DiscoveryTests(unittest.TestCase):
    def test_workflow_layout(self):
        scripts = ROOT / "scripts"
        self.assertEqual(
            {p.name for p in scripts.iterdir() if p.is_dir() and not p.name.startswith("_")},
            {"step_01_discovery", "step_02_hla_prediction"},
        )
        self.assertEqual({p.name for p in DISCOVERY.glob("source_*") if p.is_dir()}, set(BRANCHES))
        stage_dirs = {f"s{i}_{stage}" for i, stage in enumerate(discovery.STAGES)}
        for branch in BRANCHES:
            paths = {
                p.name
                for p in (DISCOVERY / branch).iterdir()
                if p.is_dir() and not p.name.startswith("_")
            }
            self.assertEqual(paths, stage_dirs)
        self.assertEqual(discovery.ROOT, ROOT)
        self.assertTrue((scripts / "step_02_hla_prediction/predict.py").is_file())

    def test_stage_imports(self):
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            POLARS_MAX_THREADS="1",
            NUMEXPR_NUM_THREADS="1",
        )
        for branch in BRANCHES:
            for i, stage in enumerate(discovery.STAGES):
                with self.subTest(branch=branch, stage=stage):
                    runner = DISCOVERY / branch / f"s{i}_{stage}" / f"run_{stage}.py"
                    self.assertTrue(runner.is_file())
                    subprocess.run(
                        [
                            sys.executable,
                            "-B",
                            "-c",
                            "import runpy,sys;runpy.run_path(sys.argv[1])",
                            str(runner),
                        ],
                        cwd=ROOT,
                        check=True,
                        env=env,
                    )

    def test_workflow_order(self):
        for branch in BRANCHES:
            with (
                self.subTest(branch=branch),
                patch("builtins.print"),
                patch.object(discovery.subprocess, "run") as runner,
                patch.object(discovery, "export_peptides") as export,
            ):
                runpy.run_path(str(DISCOVERY / branch / "run_pipeline.py"), run_name="__main__")
                self.assertEqual(
                    [Path(c.args[0][-1]).name for c in runner.call_args_list],
                    [f"run_{stage}.py" for stage in discovery.STAGES],
                )
                for i, call in enumerate(runner.call_args_list):
                    name = discovery.STAGES[i]
                    expected = DISCOVERY / branch / f"s{i}_{name}" / f"run_{name}.py"
                    self.assertEqual(Path(call.args[0][-1]), expected)
                    self.assertEqual(call.kwargs["cwd"], ROOT)
                    self.assertTrue(expected.is_file())
                self.assertTrue(all(c.kwargs["check"] for c in runner.call_args_list))
                export.assert_called_once()

    def test_isolated_stage_paths_and_threads(self):
        stale = {
            key: "stale/location"
            for key in (
                "RI_PIPELINE_OUTPUT_ROOT",
                "TAA_MAINLINE_ROOT",
                "SPLICING_S0_ROOT",
                "ANNOTATED_SJ_S0_ROOT",
                "EDITING_PROJECT_ROOT",
                "SNV_INDEL_PROJECT_ROOT",
            )
        }
        stale["POLARS_MAX_THREADS"] = "16"
        for i, branch in enumerate(BRANCHES):
            with (
                self.subTest(branch=branch),
                patch.dict(os.environ, stale),
                patch("builtins.print"),
                patch.object(discovery.subprocess, "run") as run,
                patch.object(discovery, "export_peptides") as export,
            ):
                runpy.run_path(str(DISCOVERY / branch / "run_pipeline.py"), run_name="__main__")
                output = export.call_args.args[0]
                for call in run.call_args_list:
                    env = call.kwargs["env"]
                    self.assertEqual(env["POLARS_MAX_THREADS"], "1")
                    expected = {
                        0: ("SNV_INDEL_PROJECT_ROOT", ROOT),
                        2: ("SPLICING_S0_ROOT", output / "00_event_frequency"),
                        3: ("RI_PIPELINE_OUTPUT_ROOT", output),
                        4: ("ANNOTATED_SJ_S0_ROOT", output / "00_event_frequency"),
                        5: ("EDITING_PROJECT_ROOT", ROOT),
                        6: ("TAA_MAINLINE_ROOT", output.parent),
                    }
                    if i in expected:
                        variable, path = expected[i]
                        self.assertEqual(Path(env[variable]), path)

    def test_duplicate_membership_columns_fail(self):
        membership = Mock()
        membership.open.return_value = StringIO(
            "peptide_sequence\tpeptide_length\tmhc_class\tcandidate_status\tcandidate_status\n"
            "ACDEFGHI\t8\tHLA-I\texcluded\tincluded\n"
        )
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            discovery.retained_peptides(membership, "01_SNV_INDEL")

    def test_tumor_roles_and_input_header(self):
        patients = pd.DataFrame(
            {
                "patient_id": ["a", "b", "c"],
                "study": ["x", "x", "x"],
                "sample_role": ["Tumor", "tumor", " TUMOR "],
            }
        )
        matrix = pd.DataFrame(
            {
                "transcript_id": ["tx"],
                "gene_id": ["g"],
                "a.Tumor_TPM": [11.0],
                "b.Tumor_TPM": [0.0],
                "c.Tumor_TPM": [0.0],
            }
        )
        with (
            patch.object(pd, "read_csv", side_effect=[patients, [matrix]]),
            patch("gzip.open", return_value=StringIO("\t".join(matrix.columns) + "\n")),
        ):
            values, sizes, _ = load_transcript_expression(ROOT)
        self.assertEqual(sizes["x"], 3)
        self.assertEqual(values.median_TPM_x.iloc[0], 0.0)
        with (
            patch.object(pd, "read_csv", side_effect=[patients, [matrix]]),
            patch(
                "gzip.open", return_value=StringIO("\t".join(matrix.columns) + "\ta.Tumor_TPM\n")
            ),
        ):
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                load_transcript_expression(ROOT)

    def test_gtex_incomplete_panel_and_release(self):
        mod = runpy.run_path(str(DISCOVERY / BRANCHES[-1] / "s0_event_frequency/04_gtex.py"))

        def profile(release):
            return StringIO(
                "\t".join(mod["GTEX_PROFILE_HEADER"])
                + "\n"
                + "ENST00000000001.1\tStomach\t0\ttrue\t"
                + release
                + "\tgtex_v11_structured_wide_and_tau\tRSEM_transcript_TPM_tissue_median\tGTEx_V11_RSEMv1.3.3\n"
            )

        for release in ["unknown", "GTEx_V11_GENCODE_v47"]:
            with (
                self.subTest(release=release),
                patch.object(Path, "open", return_value=profile(release)),
            ):
                with self.assertRaisesRegex(ValueError, "GTEx"):
                    mod["load_gtex_profiles"](Path("test.tsv"))

    def test_gtex_reference_panel(self):
        from scripts.step_01_discovery.shared.tissues import (
            GTEX_PANEL,
            GTEX_RELEASE,
            require_gtex_panel,
        )

        mod = runpy.run_path(str(DISCOVERY / BRANCHES[-1] / "s0_event_frequency/04_gtex.py"))
        self.assertEqual(len(GTEX_PANEL), 30)
        with self.assertRaises(ValueError):
            require_gtex_panel([*GTEX_PANEL, "Stomach"])
        rows = ["\t".join(mod["GTEX_PROFILE_HEADER"])]
        for tissue in sorted(GTEX_PANEL):
            rows.append(
                "\t".join(
                    [
                        "ENST00000000001.1",
                        tissue,
                        "9" if tissue == "Stomach" else "0",
                        "true",
                        GTEX_RELEASE,
                        "gtex_v11_structured_wide_and_tau",
                        "RSEM_transcript_TPM_tissue_median",
                        "GTEx_V11_RSEMv1.3.3",
                    ]
                )
            )
        profile = "\n".join(rows) + "\n"
        with patch.object(Path, "open", return_value=StringIO(profile)):
            data, _ = mod["load_gtex_profiles"](Path("test.tsv"))
        self.assertEqual(data["ENST00000000001.1"], "Class III")
        with patch.object(
            Path, "open", return_value=StringIO(profile.replace(GTEX_RELEASE, "unknown"))
        ):
            with self.assertRaisesRegex(ValueError, "annotation release"):
                mod["load_gtex_profiles"](Path("test.tsv"))

    def test_editing_overlap_counts(self):
        scan = runpy.run_path(str(EDITING / "s4_risk_annotation/02_exact_match_screen.py"))
        records = ["first\tAAAAAAAAAA", "first\tAAAAAAAA", "second\tACDEFGHL"]
        hits = scan["index_exact_self_matches"](["AAAAAAAA", "AAAAAAAAA", "ACDEFGHI"], records)
        self.assertEqual(hits["AAAAAAAA"], (2, 4, ("first",)))
        self.assertEqual(hits["AAAAAAAAA"], (1, 2, ("first",)))
        self.assertEqual(hits["ACDEFGHI"], (0, 0, ()))

    def test_mutation_recurrence(self):
        module = runpy.run_path(
            str(
                ROOT
                / "scripts/step_01_discovery/source_01_snv_indel/s0_event_frequency/01_input_data.py"
            )
        )
        frequencies = pd.DataFrame(
            {
                "identity_group_id": ["cosmic", "cbio", "both", "absent"],
                "frequency_cosmic": [0.01, 0.009, 0.01, 0.20],
                "frequency_cbioportal": [0.009, 0.01, 0.01, 0.0],
                "n_positive_cosmic": [10, 9, 10, 200],
                "n_positive_cbioportal": [9, 10, 10, 0],
                "n_evaluable_cosmic": [1000] * 4,
                "n_evaluable_cbioportal": [1000] * 4,
                "protein_change": ["p.G1A"] * 4,
            }
        )
        _, _, selected = module["select_groups"](frequencies, frequencies.copy())
        self.assertEqual(set(selected.identity_group_id), {"cosmic", "cbio", "both"})
        self.assertEqual(selected.loc[selected.both_ge1pct, "identity_group_id"].tolist(), ["both"])

    def test_inconsistent_mutation_frequency_is_rejected(self):
        reader = runpy.run_path(
            str(DISCOVERY / BRANCHES[0] / "s0_event_frequency/01_input_data.py")
        )
        row = {"identity_group_id": "g", "protein_change": "p.G1A"}
        for source in ("cosmic", "cbioportal"):
            row.update(
                {
                    f"n_positive_{source}": 1,
                    f"n_evaluable_{source}": 200,
                    f"frequency_{source}": 0.005,
                }
            )
        valid = pd.DataFrame([row])
        for invalid in [
            valid.assign(frequency_cosmic=0.01),
            valid.assign(n_evaluable_cbioportal=0),
        ]:
            with self.assertRaises(ValueError):
                reader["select_groups"](invalid, valid)

    def test_mutation_isoform_contexts(self):
        stage = runpy.run_path(
            str(
                ROOT
                / "scripts/step_01_discovery/source_01_snv_indel/s2_sequence_context/run_sequence_context.py"
            )
        )
        row = dict(
            source_id="SNV_INDEL",
            gene_id="GENE.1",
            protein_change="p.C2G",
            changed_region_start_aa_1based=2,
            changed_region_end_aa_1based=2,
            wt_protein_sequence="ACDEFGHI",
            mut_protein_sequence="AGDEFGHI",
            transcript_id="tx",
            variant_id="v",
            genome_build="GRCh38",
        )
        contexts = [
            dict(row, context_id="first"),
            dict(row, context_id="second", genome_build="GRCh37"),
            dict(
                row,
                context_id="distinct",
                wt_protein_sequence="ACDEFGHL",
                mut_protein_sequence="AGDEFGHL",
            ),
        ]
        stage["ANALYSIS"].adjudicate_primary_contexts(contexts)
        self.assertEqual(
            [r["context_selection_status"] for r in contexts],
            [
                "primary_protein_event_context",
                "secondary_equivalent_protein_event_context",
                "primary_protein_event_context",
            ],
        )
        self.assertIs(
            stage["RECONSTRUCTION"].reconstruct_records,
            stage["_COMPONENTS"]["06_dual_resource_rules"].reconstruct_records,
        )

    def test_s4_selection(self):
        membership = Mock()
        membership.open.return_value = StringIO(
            "peptide_sequence\tpeptide_length\tmhc_class\tcandidate_status\n"
            "ACDEFGHI\t8\tHLA-I\tincluded\n"
            "ACDEFGHI\t8\tHLA-I\tincluded\n"
            "ACDEFGHL\t8\tHLA-I\texcluded\n"
            "ACDEFGHIKLMNP\t13\tHLA-II\tincluded\n"
        )
        self.assertEqual(discovery.retained_peptides(membership, "01_SNV_INDEL"), ["ACDEFGHI"])

    def test_editing_boundaries(self):
        stage = runpy.run_path(str(EDITING / "s0_event_frequency/run_event_frequency.py"))
        call = stage["RNA"].tissue_status
        depth = np.array([30, 31, 10, 11, 9, 10, 10, 0])
        alt = np.array([3, 3, 9, 10, 3, 2, 10, 0])
        args = (
            depth,
            depth - alt,
            alt,
            stage["MIN_COVERAGE"],
            stage["MIN_ALT_READS"],
            stage["MIN_RATIO"],
            stage["MAX_RATIO"],
        )
        flags, reasons = call(*args)
        np.testing.assert_array_equal(flags, [True, False, True, False, False, False, False, False])
        np.testing.assert_array_equal(flags, reasons == "positive")
        np.testing.assert_array_equal(flags, call(*args, report_reasons=False)[0])

    def test_reference_orientation(self):
        stage = runpy.run_path(str(EDITING / "s0_event_frequency/run_event_frequency.py"))
        native = stage["RNA"].NATIVE
        rows = pd.DataFrame(
            {
                "BaseCount[A,C,G,T]": ["[7,0,3,0]", "[0,3,0,7]"],
                "Coverage-q25": [10, 10],
                "Ref": ["A", "T"],
                "Strand": [1, 0],
            }
        )
        ref, counts = native.forward_counts(rows)
        np.testing.assert_array_equal(ref, [0, 0])
        np.testing.assert_array_equal(counts, [[7, 0, 3, 0], [7, 0, 3, 0]])

    def test_study_medians_include_zeros(self):
        patients = pd.DataFrame(
            {"patient_id": ["a", "b", "c"], "study": ["x", "x", "y"], "sample_role": ["Tumor"] * 3}
        )
        matrix = pd.DataFrame(
            {
                "transcript_id": ["tx"],
                "gene_id": ["g"],
                "a.Tumor_TPM": [0.0],
                "b.Tumor_TPM": [20.0],
                "c.Tumor_TPM": [6.0],
            }
        )
        with (
            patch.object(pd, "read_csv", side_effect=[patients, [matrix]]),
            patch("gzip.open", return_value=StringIO("\t".join(matrix.columns) + "\n")),
        ):
            table, sizes, _ = load_transcript_expression(ROOT)
        self.assertEqual(sizes.to_dict(), {"x": 2, "y": 1})
        self.assertEqual(table.median_TPM_x.iloc[0], 10.0)

    def test_ri_uses_current_s0(self):
        load = runpy.run_path(
            str(
                ROOT
                / "scripts/step_01_discovery/source_04_intron_retention/s1_event_transcript/06_positive_expression.py"
            )
        )["load_event_positive_expression"]
        people = pd.DataFrame(
            {"patient_id": ["a", "b"], "study": ["x", "x"], "sample_role": ["Tumor"] * 2}
        )
        carriers = pd.DataFrame(
            {
                "event_id": ["e"],
                "formal_patient_id": ["a"],
                "study": ["x"],
                "tumor_sample_id": ["t"],
                "carrier_route": ["paired_enriched"],
            }
        )
        matrix = pd.DataFrame(
            {"transcript_id": ["tx"], "gene_id": ["g"], "a.Tumor_TPM": [4.0], "b.Tumor_TPM": [0.0]}
        )
        admission = pd.DataFrame(
            {
                "source_id": ["RI"],
                "event_id": ["e"],
                "transcript_id": ["tx"],
                "gene_id": ["g"],
                "median_TPM_x": [2.0],
            }
        )
        events = pd.DataFrame({"event_id": ["e"], "n_total": [2], "n_positive_union": [1]})
        with (
            patch.object(pd, "read_csv", side_effect=[people, [matrix], carriers]) as reader,
            patch("gzip.open", return_value=StringIO("\t".join(matrix.columns) + "\n")),
        ):
            expression, _, _ = load_transcript_expression(ROOT, ri_transcripts={"tx"})
            result, _, paths = load(ROOT / "current_S0", events, admission, expression)
            self.assertEqual(reader.call_count, 3)
        self.assertEqual(paths["ri_positive_patient_map"].parent.name, "current_S0")
        self.assertEqual(result.ri_positive_patient_median_tpm.iloc[0], 4.0)


class PredictionTests(unittest.TestCase):
    def test_one_peptide(self):
        peptide = model.prepare_peptides("ACDEFGHI")
        grid = peptide.merge(model.hla_panel(), how="cross")
        self.assertEqual(len(grid), 114)
        self.assertEqual(grid.hla_allele.nunique(), 114)

    def test_exact_identity(self):
        peptides = model.prepare_peptides(["ACDEFGHI", "ACDEFGHL", "ACDEFGHI"])
        self.assertEqual(peptides.peptide_sequence.tolist(), ["ACDEFGHI", "ACDEFGHL"])

    def test_invalid_peptides(self):
        for invalid in ([], [""], ["ACDEFGH"], ["ACDEFGHIKLMN"], ["AXDEFGHI"], ["ACDEFGHI\tid"]):
            with self.assertRaises(ValueError):
                model.prepare_peptides(invalid)

    def test_labels_and_missing_scores(self):
        scores = model.prepare_peptides(["ACDEFGHI", "ACDEFGHL", "ACDEFGHIK"])
        scores["hla_allele"] = model.ALLELES[0]
        for fields in model.SCORE_FIELDS.values():
            for col in fields.values():
                scores[col] = np.nan
        scores["netmhcpan_rank_el"] = [2.0, 0.5, np.nan]
        scores["netmhcpan_rank_neo"] = [3.0, 1.0, np.nan]
        scores["prime_percent_rank"] = [2.0, 3.0, np.nan]
        scores["bigmhc_im"] = [0.5, 0.5, np.nan]
        scores["bigmhc_el"] = [0.2, np.nan, 0.2]
        labels = model.label_scores(scores)
        self.assertEqual(labels.n_peptides_in_input_pool.tolist(), [2, 1, 2])
        self.assertEqual(labels.bigmhc_el_label_rank.iloc[0], 100)
        self.assertTrue(labels.same_pair_joint_label.iloc[0])
        self.assertFalse(labels.same_pair_joint_label.iloc[1])
        self.assertTrue(pd.isna(labels.im_any_positive.iloc[2]))

    def test_prediction_interface(self):
        # Emulate only external file IO and native calls, keeping the real joins and labels.
        def parsed(tool, seqs, panel, *unused):
            raw = seqs.merge(panel[["hla_allele"]], how="cross")
            for col in model.SCORE_FIELDS[tool].values():
                raw[col] = 1.0
            return raw

        with (
            patch.object(model, "run_tool", return_value=(None, None, None)) as run_tool,
            patch.object(model, "parse_scores", side_effect=parsed),
            patch.object(Path, "is_dir", return_value=True),
            patch.object(Path, "mkdir"),
            patch("builtins.print"),
            patch.object(pd.DataFrame, "to_csv"),
        ):
            result = model.predict("ACDEFGHI")
        self.assertEqual(run_tool.call_count, 7)
        self.assertEqual(len(result), 114)
        self.assertTrue(result.same_pair_joint_label.all())
        self.assertFalse({"patient_id", "event_id", "source_id"} & set(result))


if __name__ == "__main__":
    unittest.main()
