import json
import unittest

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from app.services.analysis import analysis_service
from app.services.gene_set import gene_set_analysis_service as sets


class PairwiseSpearmanTests(unittest.TestCase):
    def test_reranks_each_finite_intersection_with_ties(self):
        matrix = pd.DataFrame({
            "A": [1, 2, 3, 4, 5, 6, np.nan, 8, 9],
            "B": [1, 1, np.nan, np.inf, 2, 3, 3, 4, 6],
            "C": [4, 3, 9, 1, 2, 2, 8, -np.inf, 1],
        })
        r, n = sets._feature_target_correlations(matrix, ["A", "B"], chunk_size=2)
        for query in r.columns:
            drugs = analysis_service._correlate_matrix(
                matrix=matrix, target=matrix[query], method="spearman", entity_type="drug"
            ).set_index("name")
            for col in matrix:
                keep = np.isfinite(matrix[col]) & np.isfinite(matrix[query])
                ref = spearmanr(matrix[col][keep], matrix[query][keep]).statistic
                self.assertEqual(n.loc[col, query], keep.sum())
                self.assertEqual(drugs.loc[col, "n"], keep.sum())
                self.assertAlmostEqual(drugs.loc[col, "r"], ref, places=12)
                self.assertAlmostEqual(r.loc[col, query], ref, places=12)

    def test_zero_and_undefined_survive_serialization(self):
        matrix = pd.DataFrame({
            "A": [1, 2, 3, 4, 5, np.nan, np.nan, np.nan, np.nan],
            "B": [1, 5, 4, 3, 2, np.nan, np.nan, np.nan, np.nan],
            "C": [np.nan, np.nan, np.nan, np.nan, 1, 2, 3, 4, 5],
        })
        result = sets._similarity_payload(matrix=matrix, resolved=list(matrix),
                                          target_modality="gene_expression", max_clusters=3, similar_limit=3)
        rows = json.loads(json.dumps(result, allow_nan=False))["pairwise"]
        self.assertEqual(rows[0]["rho"], 0.0)
        self.assertAlmostEqual(rows[0]["distance"], np.sqrt(2))
        self.assertEqual(rows[1]["n"], 1)
        self.assertIsNone(rows[1]["rho"])
        self.assertIsNone(rows[1]["distance"])

    def test_invalid_drugs_are_excluded_before_fdr(self):
        x = pd.Series([1, 2, 3, 4, 5])
        frame = pd.DataFrame({"zero": [1, 5, 4, 3, 2], "constant": 1, "empty": np.nan,
                              "too_short": [1, 2, np.inf, np.nan, np.nan]})
        result = analysis_service._correlate_matrix(matrix=frame, target=x, method="spearman", entity_type="drug")
        self.assertEqual(result.name.tolist(), ["zero"])
        self.assertEqual(result.iloc[0][["r", "p_value", "fdr"]].tolist(), [0.0, 1.0, 1.0])
