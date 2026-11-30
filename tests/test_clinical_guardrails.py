from __future__ import annotations

import re
import unittest
from pathlib import Path

from app.main import app
from app.services.data_loader import data_loader
from scripts.inprocess_api_client import InProcessApiClient


class ClinicalGuardrailTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.project_root = Path(__file__).resolve().parents[1]
        cls._client_context = InProcessApiClient(app)
        cls.client = cls._client_context.__enter__()

    @classmethod
    def tearDownClass(cls) -> None:
        cls._client_context.__exit__(None, None, None)

    def test_runtime_manifest_panel_readiness_preserves_cautious_labels_and_reasons(self) -> None:
        readiness = data_loader.get_catalog().dataset_manifest["panel_readiness"]

        expected = {
            "trusted": {
                "gene_gene": {
                    "label": "Gene-Gene Correlation",
                    "reason": "Recovers canonical breast cancer marker structure across patient cohorts.",
                },
                "gene_pathway": {
                    "label": "Gene-Pathway Correlation",
                    "reason": "Broad pathway programs are biologically informative, but narrow mechanistic interpretation should stay conservative.",
                },
                "gene_drug": {
                    "label": "CCLE Drug Sensitivity",
                    "reason": "Useful as an exploratory in vitro association panel with explicit small-sample warnings.",
                },
            },
            "experimental": {
                "survival": {
                    "label": "Survival Analysis",
                    "reason": "Currently pooled, unadjusted, and median-split.",
                },
                "stage": {
                    "label": "Stage Association",
                    "reason": "Still sensitive to coarse and cohort-specific stage encoding.",
                },
                "druggability": {
                    "label": "DGIdb Interaction Coverage",
                    "reason": "Interaction support is not equivalent to breast cancer clinical actionability.",
                },
            },
        }

        for group_name, expected_rows in expected.items():
            observed = {row["panel"]: row for row in readiness[group_name]}
            self.assertEqual(set(observed), set(expected_rows), group_name)
            for panel_name, expected_row in expected_rows.items():
                self.assertEqual(observed[panel_name]["label"], expected_row["label"])
                self.assertEqual(observed[panel_name]["reason"], expected_row["reason"])

    def test_manifest_marks_ccle_subtype_alignment_as_heuristic(self) -> None:
        payload = self.client.get("/api/v1/metadata/manifest").json()
        ccle = next(dataset for dataset in payload["datasets"] if dataset["name"] == "CCLE")
        self.assertEqual(
            ccle["subtype_annotation"],
            "heuristic alignment to patient-style labels",
        )

    def test_manifest_exposes_cytosig_scope_and_provenance(self) -> None:
        payload = self.client.get("/api/v1/metadata/manifest").json()
        cytosig = next(
            dataset
            for dataset in payload["datasets"]
            if dataset["name"] == "OmniPath / CytoSig"
        )
        self.assertEqual(cytosig["gene_count"], 4_881)
        self.assertEqual(cytosig["cytokine_count"], 43)
        self.assertEqual(cytosig["context_scope"], "generic_human")
        self.assertIn("sha256", cytosig["provenance"])
        self.assertIn("generic-human", payload["clinical_guardrails"]["cytosig_note"])

    def test_openapi_descriptions_keep_exploratory_clinical_cautions(self) -> None:
        response = self.client.get("/openapi.json")
        self.assertEqual(response.status_code, 200, response.text)
        payload = response.json()

        info_description = payload["info"]["description"]
        self.assertIn("exploratory and not batch-adjusted", info_description)
        self.assertIn("expression-AUC association, not direct target-actionability matching", info_description)

        paths = payload["paths"]
        self.assertIn(
            "exploratory",
            paths["/api/v1/analyze/correlation"]["post"]["description"],
        )
        self.assertIn(
            "not direct target-actionability matching",
            paths["/api/v1/analyze/drug-sensitivity"]["post"]["description"],
        )
        self.assertIn(
            "exploratory rather than an adjusted prognostic model",
            paths["/api/v1/analyze/survival"]["post"]["description"],
        )
        self.assertIn(
            "cleanest harmonized option",
            paths["/api/v1/analyze/stage"]["post"]["description"],
        )
        self.assertIn(
            "not be interpreted as breast-cancer-specific clinical actionability",
            paths["/api/v1/analyze/druggability"]["post"]["description"],
        )

    def test_active_frontend_keeps_research_guardrails(self) -> None:
        main_source = (self.project_root / "frontend" / "src" / "main.jsx").read_text(encoding="utf-8")
        source = (self.project_root / "frontend" / "src" / "ExplorerApp.jsx").read_text(encoding="utf-8")

        self.assertIn("import App from './ExplorerApp.jsx'", main_source)
        self.assertIn("<ErrorBoundary>", main_source)
        expected_strings = [
            "This is a research exploration portal, not a diagnostic, prognostic, or treatment-selection system.",
            "TCGA and METABRIC are browsed separately because their expression matrices are not jointly normalized.",
            "CCLE subtype labels are cell-line proxies and should not be treated as identical to patient subtype labels.",
            "Drug sensitivity associations are expression-AUC correlations, not proof of direct targeting or patient response.",
            "CytoSig signatures are generic human perturbation evidence; they are not breast-cancer-subtype-specific experiments, p-values, or dose-response estimates.",
            "Negative Effect means higher target expression is associated with lower AUC.",
            "Other breast-cancer drugs with CCLE AUC",
            '<ContextLabel type="patient">Patient</ContextLabel>',
            '<ContextLabel type="cell">Cell-line Subtypes</ContextLabel>',
            "Applied to both stage and survival panels.",
            "Applied independently to CCLE expression–AUC and cell-line evidence.",
            "subtype: state.phenotypeSubtype",
            "ccle_subtype: state.ccleSubtype",
            "every observation is overlaid as a point",
            "Each point is one cell line",
            "Positive correlation",
            "Negative correlation",
            "replication filtering applies only to patient results",
            "Share",
            "Export",
        ]
        for text in expected_strings:
            self.assertIn(text, source)

    def test_frontend_separates_single_gene_and_molecular_set_search(self) -> None:
        source = (self.project_root / "frontend" / "src" / "ExplorerApp.jsx").read_text(encoding="utf-8")

        expected_strings = [
            "Search by single target",
            "Search by multiple targets",
            "Enter exactly one target for a single-target report.",
            "Enter at least two distinct targets for target-set analysis.",
            "target_type: targetType",
            "apiPost('/api/v1/analyze/gene-set'",
            "targetType: 'gene_set'",
            "One joint analysis, no per-gene tabs",
            "Only interactions whose two endpoints are resolved input targets are shown.",
            "Profile similarity and cluster membership never create a line.",
            "Every candidate is compared directly with each input target.",
        ]
        for text in expected_strings:
            self.assertIn(text, source)
        self.assertNotIn("isMultiGene ? 'signature' : 'gene'", source)


if __name__ == "__main__":
    unittest.main()
