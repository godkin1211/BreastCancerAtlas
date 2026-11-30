from __future__ import annotations

import unittest
import warnings

import pandas as pd
from _warning_filters import suppress_known_lifelines_deprecations
from app.main import app
from app.services.analysis import analysis_service
from scripts.run_biology_benchmarks import evaluate_case, load_cases
from scripts.inprocess_api_client import InProcessApiClient


class AnalysisRegressionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._client_context = InProcessApiClient(app)
        cls.client = cls._client_context.__enter__()
        cls.cases = load_cases()

    @classmethod
    def tearDownClass(cls) -> None:
        cls._client_context.__exit__(None, None, None)

    def test_accepted_queries_pass_current_regression_pack(self) -> None:
        failures = []
        for case in self.cases:
            result = evaluate_case(self.client, case)
            if not result["passed"]:
                failures.append(result)
        self.assertFalse(failures, failures)

    def test_correlation_confidence_payloads_are_present(self) -> None:
        payload = self.client.post(
            "/api/v1/analyze/correlation",
            json={
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "include_full_results": False,
                "top_n": 10,
            },
        ).json()
        for key in ("gene_gene", "gene_pathway", "gene_drug"):
            confidence = payload["result"][key]["confidence"]
            self.assertIn(confidence["level"], {"high", "medium", "low"})
            self.assertTrue(confidence["reasons"])
            self.assertIsNotNone(confidence["sample_count"])

    def test_survival_and_stage_confidence_payloads_are_present(self) -> None:
        with suppress_known_lifelines_deprecations():
            survival = self.client.post(
                "/api/v1/analyze/survival",
                json={
                    "target_type": "gene",
                    "target_items": ["ERBB2"],
                    "datasets": ["TCGA", "METABRIC"],
                    "subtype": "All",
                    "mutation_filters": {},
                    "survival_endpoint": "OS",
                },
            ).json()
        stage = self.client.post(
            "/api/v1/analyze/stage",
            json={
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "stage_feature": "overall_stage",
            },
        ).json()
        for payload in (survival, stage):
            confidence = payload["result"]["confidence"]
            self.assertIn(confidence["level"], {"high", "medium", "low"})
            self.assertTrue(confidence["reasons"])

    def test_correlation_statistics_include_stage_heatmap_for_rna_and_protein(self) -> None:
        cases = [
            ("gene_expression", ["TCGA", "METABRIC"]),
            ("protein_expression", ["TCGA"]),
        ]
        for modality, datasets in cases:
            with self.subTest(modality=modality):
                response = self.client.post(
                    "/api/v1/analyze/correlation",
                    json={
                        "target_type": "gene",
                        "target_items": ["ERBB2"],
                        "target_modality": modality,
                        "datasets": datasets,
                        "subtype": "All",
                        "mutation_filters": {},
                        "correlation_method": "pearson",
                        "apply_subtype_to_ccle": True,
                        "include_full_results": False,
                        "top_n": 5,
                        "r_threshold": 0.3,
                        "stage_feature": "overall_stage",
                    },
                )
                self.assertEqual(response.status_code, 200, response.text)
                payload = response.json()
                heatmap = payload["statistics"]["stage_correlation_heatmap"]
                self.assertEqual(heatmap["stage_feature"], "overall_stage")
                self.assertEqual(heatmap["threshold"], 0.3)
                self.assertIsInstance(heatmap["stages"], list)
                self.assertLessEqual(len(heatmap["rows"]), 60)
                if heatmap["rows"]:
                    row = heatmap["rows"][0]
                    self.assertIn("target", row)
                    self.assertIn("overall_r", row)
                    self.assertIn("overall_fdr", row)
                    self.assertIn("cells", row)
                    if row["cells"]:
                        cell = row["cells"][0]
                        self.assertEqual(
                            {"stage", "r", "p_value", "fdr", "n", "support_note"},
                            set(cell.keys()),
                        )
                thresholded = payload["result"]["thresholded_targets"]
                self.assertIn("positive_count", thresholded)
                self.assertIn("negative_count", thresholded)
                self.assertLessEqual(len(thresholded["positive"]), 60)
                self.assertLessEqual(len(thresholded["negative"]), 60)

    def test_protein_mode_reuses_stage_and_survival_endpoint_shapes(self) -> None:
        stage = self.client.post(
            "/api/v1/analyze/stage",
            json={
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "target_modality": "protein_expression",
                "datasets": ["TCGA"],
                "subtype": "All",
                "mutation_filters": {},
                "stage_feature": "overall_stage",
            },
        )
        self.assertEqual(stage.status_code, 200, stage.text)
        stage_payload = stage.json()
        self.assertEqual(stage_payload["method"]["target_modality"], "protein_expression")
        self.assertTrue(stage_payload["result"]["groups"])

        with suppress_known_lifelines_deprecations():
            survival = self.client.post(
                "/api/v1/analyze/survival",
                json={
                    "target_type": "gene",
                    "target_items": ["ERBB2"],
                    "target_modality": "protein_expression",
                    "datasets": ["TCGA"],
                    "subtype": "All",
                    "mutation_filters": {},
                    "survival_endpoint": "OS",
                },
            )
        self.assertEqual(survival.status_code, 200, survival.text)
        survival_payload = survival.json()
        self.assertEqual(survival_payload["method"]["target_modality"], "protein_expression")
        self.assertIn("curves", survival_payload["result"])

    def test_target_subtype_summaries_capture_expected_ordering(self) -> None:
        erbb2 = self.client.post(
            "/api/v1/analyze/correlation",
            json={
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "include_full_results": False,
                "top_n": 10,
            },
        ).json()
        esr1 = self.client.post(
            "/api/v1/analyze/correlation",
            json={
                "target_type": "gene",
                "target_items": ["ESR1"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "include_full_results": False,
                "top_n": 10,
            },
        ).json()

        for dataset_name, summary in erbb2["statistics"]["patient_target_subtype_summary"].items():
            self.assertGreater(summary["HER2"]["mean_target_score"], summary["LumA"]["mean_target_score"], dataset_name)
            self.assertGreater(summary["HER2"]["mean_target_score"], summary["Basal-like"]["mean_target_score"], dataset_name)

        for dataset_name, summary in esr1["statistics"]["patient_target_subtype_summary"].items():
            self.assertGreater(summary["LumA"]["mean_target_score"], summary["Basal-like"]["mean_target_score"], dataset_name)

        ccle_summary = erbb2["statistics"]["ccle_target_subtype_summary"]
        self.assertIn("HER2", ccle_summary)
        self.assertGreater(ccle_summary["HER2"]["mean_target_score"], ccle_summary["LumA"]["mean_target_score"])

    def test_patient_replication_status_marks_shared_erbb2_hits(self) -> None:
        payload = self.client.post(
            "/api/v1/analyze/correlation",
            json={
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "include_full_results": False,
                "top_n": 10,
            },
        ).json()
        positive_rows = {
            row["name"]: row
            for row in payload["result"]["gene_gene"]["top_positive"]
        }
        sentinel = positive_rows.get("GRB7") or positive_rows.get("STARD3")
        self.assertIsNotNone(sentinel)
        self.assertEqual(sentinel["replication_status"], "replicated")
        self.assertEqual(sentinel["consensus_tier"], "strong")
        self.assertGreater(sentinel["consensus_score"], 0)
        self.assertEqual(set(sentinel["replicated_in_datasets"]), {"TCGA", "METABRIC"})
        self.assertGreater(payload["result"]["gene_gene"]["consensus_summary"]["strong"], 0)

    def test_correlate_matrix_handles_zero_variance_without_runtime_warning(self) -> None:
        matrix = pd.DataFrame(
            {
                "CONST": [1.0, 1.0, 1.0, 1.0],
                "SIGNAL": [1.0, 2.0, 3.0, 4.0],
            }
        )
        target = pd.Series([1.0, 2.0, 3.0, 4.0], index=matrix.index)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", RuntimeWarning)
            result = analysis_service._correlate_matrix(
                matrix=matrix,
                target=target,
                method="pearson",
                entity_type="gene",
            )
        divide_warnings = [
            warning
            for warning in caught
            if "invalid value encountered in divide" in str(warning.message)
        ]
        self.assertFalse(divide_warnings, divide_warnings)
        rows = result.set_index("name")
        self.assertAlmostEqual(rows.loc["SIGNAL", "r"], 1.0, places=6)
        self.assertNotIn("CONST", rows.index)


if __name__ == "__main__":
    unittest.main()
