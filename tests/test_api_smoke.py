from __future__ import annotations

import unittest

from _warning_filters import suppress_known_lifelines_deprecations
from app.main import app
from scripts.inprocess_api_client import InProcessApiClient


class ApiSmokeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._client_context = InProcessApiClient(app)
        cls.client = cls._client_context.__enter__()

    @classmethod
    def tearDownClass(cls) -> None:
        cls._client_context.__exit__(None, None, None)

    def post_json(self, path: str, payload: dict) -> dict:
        response = self.client.post(path, json=payload)
        self.assertEqual(response.status_code, 200, response.text)
        return response.json()

    def test_manifest_exposes_runtime_capabilities(self) -> None:
        response = self.client.get("/api/v1/metadata/manifest")
        self.assertEqual(response.status_code, 200, response.text)
        payload = response.json()
        self.assertEqual(payload["platform_name"], "Breast Cancer Atlas")
        self.assertIn("analysis_capabilities", payload)
        self.assertTrue(payload["analysis_capabilities"]["survival_endpoints"])
        self.assertTrue(payload["analysis_capabilities"]["stage_features"])
        self.assertTrue(payload["analysis_capabilities"]["mutation_filters"])

    def test_correlation_exposes_dataset_support_and_target_resolution(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/correlation",
            {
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
        )
        self.assertIn("patient_dataset_support", payload["result"])
        self.assertIn("TCGA", payload["result"]["patient_dataset_support"])
        self.assertIn("METABRIC", payload["result"]["patient_dataset_support"])
        self.assertIn("consensus_summary", payload["result"]["gene_gene"])
        self.assertTrue(payload["result"]["gene_gene"]["consensus_summary"]["available"])
        self.assertIn("ccle_gene_gene", payload["result"])
        self.assertGreater(payload["result"]["ccle_gene_gene"]["total_results"], 0)
        self.assertIn("ccle_thresholded_targets", payload["result"])
        self.assertEqual(
            payload["result"]["ccle_thresholded_targets"]["r_threshold"],
            0.3,
        )
        self.assertGreater(
            payload["result"]["ccle_thresholded_targets"]["positive_count"]
            + payload["result"]["ccle_thresholded_targets"]["negative_count"],
            0,
        )
        self.assertEqual(payload["cohort_definition"]["ccle_gene_sample_count"], 30)
        ccle_rows = (
            payload["result"]["ccle_thresholded_targets"]["positive"]
            + payload["result"]["ccle_thresholded_targets"]["negative"]
        )
        self.assertTrue(ccle_rows)
        patient_self = payload["result"]["thresholded_targets"]["positive"][0]
        ccle_self = payload["result"]["ccle_thresholded_targets"]["positive"][0]
        for self_row in (patient_self, ccle_self):
            self.assertEqual(self_row["name"], "ERBB2")
            self.assertEqual(self_row["r"], 1.0)
            self.assertTrue(self_row["is_self_correlation"])
            self.assertIsNone(self_row["fdr"])
        self.assertTrue(all(row["name"] != "ERBB2" for row in ccle_rows[1:]))
        self.assertTrue(all(3 <= row["n"] <= 30 for row in ccle_rows))
        self.assertEqual(
            payload["statistics"]["patient_target_resolution"]["resolved_items"],
            ["ERBB2"],
        )
        top_gene = (
            payload["result"]["gene_gene"]["top_positive"]
            or payload["result"]["gene_gene"]["top_negative"]
        )[0]
        self.assertIn("fdr", top_gene)
        self.assertIn("interaction_tier", top_gene)
        self.assertIn("consensus_tier", top_gene)

    def test_gene_set_endpoint_returns_joint_similarity_enrichment_and_drug_blocks(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/gene-set",
            {
                "datasets": ["TCGA"],
                "subtype": "All",
                "mutation_filters": {},
                "stage_filters": {},
                "target_items": ["ESR1", "PGR", "FOXA1"],
                "target_modality": "gene_expression",
                "ccle_subtype": "All",
                "similar_limit": 5,
                "pathway_limit": 5,
                "drug_limit": 5,
            },
        )
        self.assertEqual(
            payload["target_resolution"]["resolved_items"],
            ["ESR1", "PGR", "FOXA1"],
        )
        self.assertEqual(len(payload["similarity"]["pairwise"]), 3)
        self.assertGreaterEqual(payload["similarity"]["cluster_count"], 1)
        feature_search = payload["similarity"]["similar_features"]
        self.assertEqual(feature_search["method"], "Direct per-input Spearman correlation")
        self.assertEqual(feature_search["support_threshold_rho"], 0.3)
        self.assertTrue(feature_search["shared_results"])
        self.assertTrue(
            all(
                row["supporting_target_count"] >= feature_search["minimum_shared_target_count"]
                for row in feature_search["shared_results"]
            )
        )
        self.assertEqual(
            [item["target"] for item in feature_search["by_target"]],
            ["ESR1", "PGR", "FOXA1"],
        )
        self.assertTrue(all(item["results"] for item in feature_search["by_target"]))
        first_match = feature_search["by_target"][0]["results"][0]
        self.assertEqual(first_match["selected_target"], "ESR1")
        self.assertGreaterEqual(first_match["selected_target_rho"], 0.3)
        self.assertEqual(
            [item["target"] for item in first_match["target_correlations"]],
            ["ESR1", "PGR", "FOXA1"],
        )
        self.assertNotIn("prototype_rho", first_match)
        survival = payload["survival"]
        self.assertEqual(survival["requested_count"], 3)
        self.assertEqual(survival["request"]["survival_endpoint"], "OS")
        self.assertEqual([row["gene"] for row in survival["results"]], ["ESR1", "PGR", "FOXA1"])
        for row in survival["results"]:
            single = self.post_json("/api/v1/analyze/survival", row["request"])
            self.assertEqual(row["log_rank_p_value"], single["result"]["log_rank_p_value"])
            self.assertEqual(row["hazard_ratio"], single["result"]["hazard_ratio"])
            self.assertIsNotNone(row["fdr"])
        shared_tf = payload["shared_tf_evidence"]
        shared_rbp = payload["shared_rbp_evidence"]
        self.assertTrue(shared_rbp["available"])
        self.assertEqual(shared_rbp["query_genes"], ["ESR1", "PGR", "FOXA1"])
        self.assertTrue(shared_rbp["results"])
        for row in shared_rbp["results"]:
            self.assertGreaterEqual(row["matched_query_count"], 2)
            self.assertEqual(row["matched_query_count"], len(set(row["matched_queries"])))
            for pair in row["evidence"]:
                self.assertIn(pair["rna_symbol"], shared_rbp["query_genes"])
                self.assertEqual(pair["protein_gene"], row["protein_gene"])
        self.assertTrue(shared_tf["available"])
        self.assertEqual(shared_tf["query_tfs"], ["ESR1", "PGR", "FOXA1"])
        for direction in ["upstream", "downstream"]:
            block = shared_tf[direction]
            self.assertTrue(block["results"])
            self.assertGreaterEqual(block["total_count"], len(block["results"]))
            for row in block["results"]:
                self.assertGreaterEqual(row["matched_query_count"], 2)
                self.assertEqual(row["matched_query_count"], len(set(row["matched_queries"])))
                for pair in row["evidence"]:
                    self.assertEqual(pair["tf_gene" if direction == "upstream" else "target_gene"], row["gene"])
                    self.assertIn(pair["target_gene" if direction == "upstream" else "tf_gene"], shared_tf["query_genes"])
        self.assertTrue(payload["pathway_enrichment"]["analyses"][0]["results"])
        self.assertTrue(payload["shared_drug_sensitivity"]["available"])
        self.assertEqual(payload["shared_drug_sensitivity"]["minimum_gene_count"], 2)
        self.assertEqual(payload["multi_target_drugs"]["minimum_target_gene_count"], 2)
        self.assertNotIn("embedding", payload["similarity"])
        self.assertEqual(payload["input_interactions"]["edge_count"], 3)
        self.assertEqual(
            {
                (edge["source"], edge["target"])
                for edge in payload["input_interactions"]["edges"]
            },
            {("ESR1", "FOXA1"), ("ESR1", "PGR"), ("FOXA1", "PGR")},
        )
        self.assertTrue(
            all(
                edge["source"] in {"ESR1", "PGR", "FOXA1"}
                and edge["target"] in {"ESR1", "PGR", "FOXA1"}
                for edge in payload["input_interactions"]["edges"]
            )
        )
        self.assertEqual(
            payload["omitted_analyses"],
            [
                "Interaction-neighbor expansion beyond the resolved input targets",
                "Full TF-network expansion beyond shared ChIP-Atlas evidence tables",
            ],
        )

    def test_evidence_annotations_separate_prognosis_drug_relevance_and_fda_verification(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/evidence-annotations",
            {
                "datasets": ["TCGA"],
                "subtype": "All",
                "mutation_filters": {},
                "stage_filters": {},
                "genes": ["ESR1", "ERBB2"],
                "drugs": ["tamoxifen", "practolol (PRISM:BRD-A41304429-001-14-8)"],
                "target_modality": "gene_expression",
                "survival_endpoint": "OS",
            },
        )
        self.assertEqual([row["gene_symbol"] for row in payload["genes"]], ["ESR1", "ERBB2"])
        self.assertIn(payload["genes"][0]["prognosis"]["status"], {
            "replicated_signal",
            "supported_signal",
            "single_cohort_signal",
            "discordant",
            "not_supported",
            "unavailable",
        })
        self.assertIn("matched_drug_count", payload["genes"][0]["drug_relevance"])
        drug_lookup = {row["query_name"]: row for row in payload["drugs"]}
        self.assertTrue(drug_lookup["tamoxifen"]["fda_approved"])
        self.assertEqual(drug_lookup["tamoxifen"]["fda_status"], "verified_approved")
        self.assertIsNone(drug_lookup["practolol (PRISM:BRD-A41304429-001-14-8)"]["fda_approved"])
        self.assertEqual(payload["sources"]["fda"]["name"], "FDA Drugs@FDA")

    def test_correlation_accepts_independent_patient_and_ccle_subtypes(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/correlation",
            {
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA"],
                "subtype": "LumA",
                "ccle_subtype": "HER2",
                "mutation_filters": {},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": False,
                "include_full_results": False,
                "top_n": 3,
            },
        )
        cohort = payload["cohort_definition"]
        self.assertEqual(cohort["patient_subtype"], "LumA")
        self.assertEqual(cohort["ccle_subtype"], "HER2")
        self.assertGreater(cohort["patient_sample_count"], 0)
        self.assertGreater(cohort["ccle_sample_count"], 0)
        self.assertEqual(cohort["ccle_gene_sample_count"], cohort["ccle_sample_count"])
        self.assertEqual(set(cohort["ccle_subtype_counts"]), {"HER2"})

    def test_drug_sensitivity_response_shape_is_endpoint_specific(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/drug-sensitivity",
            {
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "subtype": "All",
                "correlation_method": "pearson",
                "apply_subtype_filter": True,
                "include_full_results": False,
                "top_n": 10,
            },
        )
        self.assertIn("result", payload)
        self.assertIn("top_positive", payload["result"])
        self.assertNotIn("gene_gene", payload["result"])
        self.assertIn("ccle_target_resolution", payload["statistics"])

    def test_survival_provenance_reports_tcga_only_for_dfs(self) -> None:
        with suppress_known_lifelines_deprecations():
            payload = self.post_json(
                "/api/v1/analyze/survival",
                {
                    "target_type": "gene",
                    "target_items": ["ERBB2"],
                    "datasets": ["TCGA", "METABRIC"],
                    "subtype": "All",
                    "mutation_filters": {},
                    "survival_endpoint": "DFS",
                },
            )
        self.assertEqual(payload["data_sources"], ["TCGA"])
        self.assertTrue(
            any("valid rows only for TCGA" in warning for warning in payload["warnings"])
        )

    def test_low_event_survival_guardrail_omits_hazard_ratio(self) -> None:
        with suppress_known_lifelines_deprecations():
            payload = self.post_json(
                "/api/v1/analyze/survival",
                {
                    "target_type": "gene",
                    "target_items": ["ERBB2"],
                    "datasets": ["TCGA", "METABRIC"],
                    "subtype": "Normal",
                    "mutation_filters": {},
                    "survival_endpoint": "DSS",
                },
            )
        self.assertIsNone(payload["result"]["hazard_ratio"])
        self.assertTrue(
            any("Hazard ratio is omitted because the survival split is low-event" in warning for warning in payload["warnings"])
        )
        self.assertTrue(
            any("median-split view without covariate adjustment" in warning for warning in payload["warnings"])
        )

    def test_stage_provenance_reports_tcga_only_for_t_stage(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/stage",
            {
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "stage_feature": "t_stage",
            },
        )
        self.assertEqual(payload["data_sources"], ["TCGA"])
        self.assertTrue(
            any("usable rows only for TCGA" in warning for warning in payload["warnings"])
        )

    def test_pooled_overall_stage_uses_canonical_labels_and_flags_sparse_groups(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/stage",
            {
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "stage_feature": "overall_stage",
            },
        )
        self.assertEqual(
            [group["label"] for group in payload["result"]["groups"]],
            ["Stage 0", "Stage I", "Stage II", "Stage III", "Stage IV"],
        )
        self.assertFalse(
            any("Overall-stage labels are not harmonized" in warning for warning in payload["warnings"])
        )
        self.assertTrue(
            any("Some retained stage groups are sparse (n<10)" in warning for warning in payload["warnings"])
        )

    def test_mutation_filter_changes_patient_sample_count(self) -> None:
        base_payload = self.post_json(
            "/api/v1/analyze/correlation",
            {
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
        )
        filtered_payload = self.post_json(
            "/api/v1/analyze/correlation",
            {
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {"TP53": "MUT"},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "include_full_results": False,
                "top_n": 10,
            },
        )
        self.assertLess(
            filtered_payload["cohort_definition"]["patient_sample_count"],
            base_payload["cohort_definition"]["patient_sample_count"],
        )

        nonsense_payload = self.post_json(
            "/api/v1/analyze/correlation",
            {
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {"TP53_VARIANT_TYPE": "Nonsense mutation"},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "include_full_results": False,
                "top_n": 10,
            },
        )
        self.assertEqual(
            nonsense_payload["cohort_definition"]["patient_sample_count"],
            141,
        )

    def test_mutation_metadata_is_tp53_only(self) -> None:
        response = self.client.get("/api/v1/metadata/mutation-features")
        self.assertEqual(response.status_code, 200, response.text)
        items = response.json()["items"]
        self.assertEqual(
            [item["field"] for item in items],
            ["TP53", "TP53_VARIANT_TYPE", "TP53_FUNCTIONAL_EFFECT"],
        )
        variant_type = next(
            item for item in items if item["field"] == "TP53_VARIANT_TYPE"
        )
        self.assertEqual(variant_type["by_dataset"]["TCGA"]["Nonsense mutation"], 46)
        self.assertEqual(
            variant_type["by_dataset"]["METABRIC"]["Nonsense mutation"], 95
        )
        self.assertTrue(variant_type["counts_may_overlap"])

    def test_non_tp53_mutation_filter_is_rejected(self) -> None:
        response = self.client.post(
            "/api/v1/analyze/correlation",
            json={
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "datasets": ["TCGA"],
                "subtype": "All",
                "mutation_filters": {"PIK3CA": "MUT"},
                "correlation_method": "pearson",
                "include_full_results": False,
                "top_n": 10,
            },
        )
        self.assertEqual(response.status_code, 400, response.text)
        self.assertIn("Only TP53 mutation filters are supported", response.text)

    def test_pooled_patient_warning_and_confidence_reason_are_present(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/correlation",
            {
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
        )
        self.assertTrue(
            any("not batch-adjusted" in warning for warning in payload["warnings"])
        )
        self.assertIn(
            "warning_limited_interpretation",
            payload["result"]["gene_gene"]["confidence"]["reasons"],
        )

    def test_cross_modal_target_resolution_warning_is_explicit(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/correlation",
            {
                "target_type": "signature",
                "target_items": ["ESR1", "AARS1"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "include_full_results": False,
                "top_n": 10,
            },
        )
        self.assertNotEqual(
            payload["statistics"]["patient_target_resolution"]["resolved_items"],
            payload["statistics"]["ccle_target_resolution"]["resolved_items"],
        )
        self.assertTrue(
            any("Target resolution differs between patient and CCLE matrices" in warning for warning in payload["warnings"])
        )

    def test_partial_missing_target_warning_survives_signature_analysis(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/correlation",
            {
                "target_type": "signature",
                "target_items": ["ESR1", "FOXA1", "NOT_A_GENE"],
                "datasets": ["TCGA", "METABRIC"],
                "subtype": "All",
                "mutation_filters": {},
                "correlation_method": "pearson",
                "apply_subtype_to_ccle": True,
                "include_full_results": False,
                "top_n": 10,
            },
        )
        self.assertTrue(
            any("Missing target items: NOT_A_GENE" in warning for warning in payload["warnings"])
        )
        self.assertGreater(payload["result"]["gene_gene"]["total_results"], 0)

    def test_small_ccle_subtype_warnings_are_explicit(self) -> None:
        payload = self.post_json(
            "/api/v1/analyze/drug-sensitivity",
            {
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "subtype": "HER2",
                "correlation_method": "pearson",
                "apply_subtype_filter": True,
                "include_full_results": False,
                "top_n": 10,
            },
        )
        self.assertTrue(
            any("heuristic" in warning.lower() for warning in payload["warnings"])
        )
        self.assertTrue(
            any("only n=" in warning.lower() for warning in payload["warnings"])
        )
        self.assertEqual(len(payload["warnings"]), len(set(payload["warnings"])))
        displayed_rows = payload["result"]["top_negative"] + payload["result"]["top_positive"]
        self.assertEqual(displayed_rows, [])
        self.assertFalse(
            any("Displayed CCLE drug hits include" in warning for warning in payload["warnings"])
        )


if __name__ == "__main__":
    unittest.main()
