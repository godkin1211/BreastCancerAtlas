from __future__ import annotations

import unittest

import numpy as np
import pandas as pd

from app.main import app
from app.services.gene_set import gene_set_analysis_service
from app.services.relationships import relationship_service
from scripts.inprocess_api_client import InProcessApiClient


class ExtendedApiContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._client_context = InProcessApiClient(app)
        cls.client = cls._client_context.__enter__()

    @classmethod
    def tearDownClass(cls) -> None:
        cls._client_context.__exit__(None, None, None)

    def assert_matches_semantic_root(self, entity: str, payload: dict) -> None:
        schema_response = self.client.get(f"/api/v1/metadata/schema/{entity}")
        self.assertEqual(schema_response.status_code, 200, schema_response.text)
        required = set(schema_response.json().get("required", []))
        self.assertTrue(required.issubset(payload), sorted(required - set(payload)))

    def test_input_target_subnetwork_keeps_isolated_nodes_without_inventing_edges(self) -> None:
        payload = relationship_service.input_target_subnetwork(
            targets=["A1BG", "A1CF"],
            target_modality="gene_expression",
        )
        self.assertEqual(payload["edge_count"], 0)
        self.assertEqual(payload["edges"], [])
        self.assertEqual(payload["isolated_targets"], ["A1BG", "A1CF"])
        self.assertEqual([node["id"] for node in payload["nodes"]], ["A1BG", "A1CF"])

    def test_batched_feature_target_correlations_match_pairwise_correlations(self) -> None:
        frame = pd.DataFrame(
            {
                "A": [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
                "B": [6.0, 5.0, np.nan, 3.0, 2.0, 1.0],
                "C": [1.0, 3.0, 2.0, 5.0, 4.0, 6.0],
                "D": [2.0, 4.0, 1.0, 6.0, 3.0, 5.0],
            }
        )
        correlations, counts = gene_set_analysis_service._feature_target_correlations(
            frame,
            ["A", "B"],
            chunk_size=2,
        )
        complete_correlations, complete_counts = (
            gene_set_analysis_service._feature_target_correlations(
                frame.drop(columns="B"),
                ["A"],
                chunk_size=2,
            )
        )
        for feature in frame.columns:
            for target in ["A", "B"]:
                paired = pd.concat(
                    [frame[feature].rename("feature"), frame[target].rename("target")],
                    axis=1,
                ).dropna()
                expected = paired["feature"].corr(paired["target"], method="spearman") if len(paired) >= 5 else np.nan
                if pd.isna(expected):
                    self.assertTrue(pd.isna(correlations.loc[feature, target]))
                else:
                    self.assertAlmostEqual(correlations.loc[feature, target], expected, places=5)
                self.assertEqual(counts.loc[feature, target], len(paired))
        self.assertAlmostEqual(complete_correlations.loc["C", "A"], frame["C"].corr(frame["A"], method="spearman"), places=5)
        self.assertEqual(complete_counts.loc["C", "A"], len(frame))

    def test_browse_subtype_response_matches_semantic_root(self) -> None:
        response = self.client.get(
            "/api/v1/browse/subtype?dataset=TCGA&subtype=HER2&target_modality=gene_expression&limit=3"
        )
        self.assertEqual(response.status_code, 200, response.text)
        self.assert_matches_semantic_root("browse_subtype_response", response.json())

    def test_relationship_lookup_response_matches_semantic_root(self) -> None:
        response = self.client.get(
            "/api/v1/relationships/gene/ERBB2?dataset=TCGA&subtype=HER2&ccle_subtype=HER2&limit=3"
        )
        self.assertEqual(response.status_code, 200, response.text)
        self.assert_matches_semantic_root("relationship_lookup_response", response.json())

    def test_relationship_evidence_only_omits_heavy_therapeutic_blocks(self) -> None:
        response = self.client.get(
            "/api/v1/relationships/gene/PIK3CA?dataset=TCGA&subtype=All&limit=3&evidence_only=true"
        )
        self.assertEqual(response.status_code, 200, response.text)
        result = response.json()["result"]
        self.assertIn("pathway_membership", result)
        self.assertIn("knocktf_regulators", result)
        self.assertIn("chip_atlas_regulators", result)
        self.assertIn("chip_atlas_targets", result)
        self.assertIn("rna_rna_interactions", result)
        self.assertIn("cytosig_cytokine_response", result)
        self.assertNotIn("ccle_drugs", result)
        self.assertNotIn("depmap_dependency", result)
        self.assertNotIn("dgidb_interactions", result)
        self.assertNotIn("therapeutic_strategy", result)

    def test_relationship_lookup_exposes_chip_atlas_tf_binding(self) -> None:
        response = self.client.get(
            "/api/v1/relationships/gene/ESR1?dataset=TCGA%2BMETABRIC&subtype=LumA&limit=5&evidence_only=true"
        )
        self.assertEqual(response.status_code, 200, response.text)
        result = response.json()["result"]
        targets = result["chip_atlas_targets"]
        regulators = result["chip_atlas_regulators"]
        self.assertTrue(targets)
        self.assertTrue(regulators)
        self.assertTrue(all(row["evidence_source"] == "ChIP-Atlas" for row in targets))
        self.assertTrue(all(row["genome_build"] == "hg38" for row in targets))
        self.assertTrue(all(row["tss_window_kb"] == 5 for row in targets))
        self.assertGreaterEqual(
            targets[0]["supporting_experiment_count"],
            targets[-1]["supporting_experiment_count"],
        )

    def test_parp1_protein_rna_rows_warn_when_rna_is_not_measured(self) -> None:
        response = self.client.get(
            "/api/v1/relationships/gene/PARP1?dataset=TCGA&subtype=All&limit=20&evidence_only=true"
        )
        self.assertEqual(response.status_code, 200, response.text)
        payload = response.json()
        rows = payload["result"]["protein_rna_interactions"]
        mirna_rows = [row for row in rows if row["rna_category"] == "miRNA"]
        self.assertTrue(mirna_rows)
        self.assertTrue(all(row["evidence_summary"] == "PAR-CLIP" for row in mirna_rows))
        self.assertTrue(all(row["rna_gene_valid_value_count"] is None for row in mirna_rows))
        self.assertTrue(
            any("not measured" in warning for warning in payload["warnings"]),
            payload["warnings"],
        )

    def test_relationship_lookup_exposes_cytosig_consensus_response(self) -> None:
        response = self.client.get(
            "/api/v1/relationships/gene/STAT1?dataset=TCGA&subtype=All&limit=5"
        )
        self.assertEqual(response.status_code, 200, response.text)
        result = response.json()["result"]["cytosig_cytokine_response"]
        summary = result["summary"]
        self.assertGreater(summary["matched_cytokine_count"], 0)
        self.assertEqual(summary["context_scope"], "generic_human")
        self.assertEqual(summary["evidence_class"], "consensus_perturbation_signature")
        self.assertTrue(result["upregulated"])
        self.assertTrue(result["downregulated"])
        self.assertEqual(result["upregulated"][0]["source_database"], "CytoSig")
        self.assertGreaterEqual(
            result["upregulated"][0]["absolute_score"],
            result["upregulated"][-1]["absolute_score"],
        )

    def test_correlation_scatter_response_matches_semantic_root(self) -> None:
        response = self.client.post(
            "/api/v1/analyze/correlation-scatter",
            json={
                "datasets": ["TCGA"],
                "subtype": "All",
                "mutation_filters": {},
                "stage_filters": {},
                "target_type": "gene",
                "target_items": ["PIK3CA"],
                "target_modality": "gene_expression",
                "feature_name": "KCNMB2",
                "correlation_method": "pearson",
                "stage_feature": "overall_stage",
            },
        )
        self.assertEqual(response.status_code, 200, response.text)
        payload = response.json()
        self.assert_matches_semantic_root("correlation_scatter_response", payload)
        self.assertFalse(payload["diagnostics"]["outlier_driven"])
        self.assertFalse(payload["diagnostics"]["rank_disagreement"])
        self.assertEqual(
            payload["diagnostics"]["most_influential_sample_id"],
            "TCGA-A2-A04P",
        )
        influential = [point for point in payload["points"] if point["is_most_influential"]]
        self.assertEqual(len(influential), 1)
        self.assertEqual(influential[0]["sample_id"], "TCGA-A2-A04P")
        self.assertFalse(any("Outlier-driven Pearson" in item for item in payload["warnings"]))

    def test_target_expression_overview_keeps_all_patient_and_ccle_subtypes(self) -> None:
        for dataset in ("TCGA", "METABRIC"):
            with self.subTest(dataset=dataset):
                response = self.client.post(
                    "/api/v1/analyze/target-expression-overview",
                    json={
                        "datasets": [dataset],
                        "target_type": "gene",
                        "target_items": ["ERBB2"],
                        "target_modality": "gene_expression",
                    },
                )
                self.assertEqual(response.status_code, 200, response.text)
                payload = response.json()
                self.assert_matches_semantic_root(
                    "target_expression_overview_response",
                    payload,
                )
                self.assertEqual(payload["scope"], "all_subtypes_unfiltered")
                patient = payload["patient"]
                ccle = payload["ccle"]
                self.assertEqual(patient["observation_count"], len(patient["points"]))
                self.assertEqual(ccle["observation_count"], len(ccle["points"]))
                self.assertGreater(patient["observation_count"], 1_000)
                self.assertGreaterEqual(
                    len({point["subtype"] for point in patient["points"]}),
                    5,
                )
                self.assertTrue(
                    all(point["dataset"] == dataset for point in patient["points"])
                )
                self.assertEqual(ccle["observation_count"], 30)
                self.assertGreaterEqual(
                    len({point["subtype"] for point in ccle["points"]}),
                    4,
                )
                self.assertTrue(
                    all(point["dataset"] == "CCLE" for point in ccle["points"])
                )

    def test_pathway_correlation_scatter_reads_patient_pathway_scores(self) -> None:
        response = self.client.post(
            "/api/v1/analyze/correlation-scatter",
            json={
                "datasets": ["TCGA"],
                "subtype": "All",
                "mutation_filters": {},
                "stage_filters": {},
                "target_type": "gene",
                "target_items": ["ERBB2"],
                "target_modality": "gene_expression",
                "feature_name": "GRB7 events in ERBB2 signaling",
                "feature_type": "pathway",
                "correlation_method": "pearson",
                "stage_feature": "overall_stage",
            },
        )
        self.assertEqual(response.status_code, 200, response.text)
        payload = response.json()
        self.assertEqual(payload["feature_entity_type"], "pathway")
        self.assertEqual(payload["feature_name"], "GRB7 events in ERBB2 signaling")
        self.assertEqual(payload["n"], 1082)
        self.assertGreater(payload["r"], 0.0)
        self.assertEqual(len(payload["points"]), payload["n"])


if __name__ == "__main__":
    unittest.main()
