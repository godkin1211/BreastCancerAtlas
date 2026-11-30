from __future__ import annotations

import unittest

import pandas as pd

from app.services.analysis import analysis_service


class MultiOmicsServiceShapeTests(unittest.TestCase):
    def _context(self) -> tuple[dict, dict]:
        index = ["S1", "S2", "S3", "S4", "S5", "S6"]
        clinical = pd.DataFrame(
            {
                "dataset": ["TCGA"] * 6,
                "overall_stage": ["Stage I", "Stage I", "Stage I", "Stage II", "Stage II", "Stage II"],
            },
            index=index,
        )
        matrix = pd.DataFrame(
            {
                "POS": [1.0, 2.0, 3.0, 1.0, 3.0, 5.0],
                "NEG": [6.0, 5.0, 4.0, 5.0, 3.0, 1.0],
            },
            index=index,
        )
        target = pd.Series([1.0, 2.0, 3.0, 1.0, 3.0, 5.0], index=index)
        return {"clinical": clinical, "expression": matrix}, {"series": target}

    def test_stage_heatmap_shape_for_rna_candidates(self) -> None:
        patient_context, target_result = self._context()
        candidates = pd.DataFrame(
            {
                "name": ["POS", "NEG"],
                "entity_type": ["gene", "gene"],
                "r": [0.9, -0.8],
                "p_value": [0.01, 0.02],
                "fdr": [0.02, 0.03],
                "n": [6, 6],
                "direction": ["positive", "negative"],
            }
        )
        payload = analysis_service._stage_correlation_heatmap_payload(
            patient_context=patient_context,
            target_result=target_result,
            candidate_frame=candidates,
            method="pearson",
            stage_feature="overall_stage",
            r_threshold=0.3,
        )

        self.assertEqual(payload["stage_feature"], "overall_stage")
        self.assertEqual(payload["threshold"], 0.3)
        self.assertEqual(payload["stages"], ["Stage I", "Stage II"])
        self.assertEqual([row["target"] for row in payload["rows"]], ["POS", "NEG"])
        self.assertEqual(set(payload["rows"][0]["cells"][0]), {"stage", "r", "p_value", "fdr", "n", "support_note"})

    def test_thresholded_targets_caps_display_rows_for_protein_candidates(self) -> None:
        candidates = pd.DataFrame(
            {
                "name": [f"P{i}" for i in range(75)],
                "entity_type": ["protein"] * 75,
                "r": [0.9 - i * 0.001 for i in range(75)],
                "p_value": [0.01] * 75,
                "fdr": [0.02] * 75,
                "n": [30] * 75,
                "direction": ["positive"] * 75,
            }
        )
        payload = analysis_service._thresholded_targets_payload(candidates, r_threshold=0.3)

        self.assertEqual(payload["positive_count"], 75)
        self.assertEqual(len(payload["positive"]), 60)
        self.assertEqual(payload["negative_count"], 0)

    def test_scatter_diagnostics_detect_single_point_driven_pearson_result(self) -> None:
        frame = pd.DataFrame(
            {
                "x": [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 100.0],
                "y": [0.5, -0.2, 0.3, -0.4, 0.1, -0.1, 100.0],
            },
            index=["S1", "S2", "S3", "S4", "S5", "S6", "OUTLIER"],
        )

        diagnostics = analysis_service._scatter_diagnostics(frame)

        self.assertTrue(diagnostics["outlier_driven"])
        self.assertTrue(diagnostics["rank_disagreement"])
        self.assertEqual(diagnostics["most_influential_sample_id"], "OUTLIER")
        self.assertGreater(diagnostics["max_leave_one_out_delta"], 0.2)
        self.assertGreater(diagnostics["pearson_spearman_delta"], 0.3)
        self.assertGreater(diagnostics["central_view"]["excluded_count"], 0)

    def test_scatter_diagnostics_keep_stable_linear_result_unflagged(self) -> None:
        frame = pd.DataFrame(
            {
                "x": [float(value) for value in range(20)],
                "y": [float(value * 2 + (0.1 if value % 2 else -0.1)) for value in range(20)],
            },
            index=[f"S{value}" for value in range(20)],
        )

        diagnostics = analysis_service._scatter_diagnostics(frame)

        self.assertFalse(diagnostics["outlier_driven"])
        self.assertFalse(diagnostics["rank_disagreement"])
        self.assertLess(diagnostics["max_leave_one_out_delta"], 0.2)

    def test_ranked_gene_rows_expose_outlier_support_warning(self) -> None:
        index = ["S1", "S2", "S3", "S4", "S5", "S6", "OUTLIER"]
        target = pd.Series([0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 100.0], index=index)
        matrix = pd.DataFrame(
            {"FEATURE": [0.5, -0.2, 0.3, -0.4, 0.1, -0.1, 100.0]},
            index=index,
        )
        result_frame = analysis_service._correlate_matrix(
            matrix=matrix,
            target=target,
            method="pearson",
            entity_type="gene",
        )

        annotated = analysis_service._annotate_ranked_scatter_sensitivity(
            frame=result_frame,
            matrix=matrix,
            target=target,
        )
        record = analysis_service._rows_to_records(annotated)[0]

        self.assertTrue(record["outlier_diagnostic_evaluated"])
        self.assertTrue(record["outlier_driven"])
        self.assertEqual(record["most_influential_sample_id"], "OUTLIER")
        self.assertGreater(record["max_leave_one_out_delta"], 0.2)


if __name__ == "__main__":
    unittest.main()
