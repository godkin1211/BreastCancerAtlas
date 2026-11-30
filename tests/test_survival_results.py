from __future__ import annotations

import copy
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test

from app.api.schemas import GeneSetAnalysisRequest, SurvivalRequest
from app.services.analysis import AnalysisService
from app.services.gene_set_survival import query_survival_table
from app.services.survival_cache import SurvivalResultCache, survival_key


class SurvivalResultTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.cache = SurvivalResultCache(Path(self.temp.name) / "cache.sqlite3")
        self.service = AnalysisService()
        rng = np.random.default_rng(83)
        values = rng.normal(size=180)
        clinical = pd.DataFrame({
            "dataset": "TCGA", "canonical_subtype": "LumA",
            "os_months": rng.exponential(45 * np.exp(-0.6 * values)),
            "os_event": rng.binomial(1, .8, 180),
        })
        self.context = {"clinical": clinical, "expression": pd.DataFrame({"A": values, "B": rng.normal(size=180), "CONSTANT": 1.0}),
                        "dataset_breakdown": [{"dataset": "TCGA", "sample_count": 180}], "warnings": []}
        self.request = SurvivalRequest(datasets=["TCGA"], target_items=["A"])
        for name, value in [("app.services.survival_cache.survival_result_cache", self.cache),
                            ("app.services.data_loader.data_loader.survival_source_fingerprint", "fixture-v1")]:
            patcher = patch(name, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        patcher = patch("app.services.data_loader.data_loader.get_catalog", return_value=object())
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_exact_context_keys_and_source_versions_do_not_collide(self):
        base = self.request.model_dump()
        key = survival_key(base, "v1")
        for field, value in [("datasets", ["METABRIC"]), ("subtype", "LumA"), ("target_items", ["B"]),
                             ("target_modality", "protein_expression"), ("survival_endpoint", "DSS"),
                             ("mutation_filters", {"TP53": "MUT"}), ("stage_filters", {"t_stage": ["T2"]})]:
            self.assertNotEqual(key, survival_key({**base, field: value}, "v1"), field)
        self.assertNotEqual(key, survival_key(base, "v2"))
        self.assertEqual(key, survival_key({**base, "target_items": [" a "]}, "v1"))
        self.assertEqual(survival_key({**base, "stage_filters": {"t_stage": ["T1", "T2"]}}, "v1"),
                         survival_key({**base, "stage_filters": {"t_stage": ["T2", "T1", "T2"]}}, "v1"))

    def test_cache_roundtrip_and_old_source_cache_miss(self):
        base = self.request.model_dump()
        self.assertIsNone(self.cache.get(base, "v1"))
        self.assertFalse(self.cache.path.exists())
        self.assertTrue(self.cache.put_many([(base, {"response": {"result": {"x": 1}}})], "v1", "precomputed"))
        self.assertEqual(self.cache.get(base, "v1")["origin"], "precomputed")
        self.assertIsNone(self.cache.get(base, "v2"))
        self.assertIsNone(self.cache.get({**base, "subtype": "LumA"}, "v1"))

    def test_cached_and_single_result_match_direct_logrank_and_numeric_only_cox(self):
        response, status = self.service.survival_cached(self.request, self.context)
        self.assertEqual(status, "computed")
        result = response["result"]
        frame = pd.DataFrame({"time": self.context["clinical"].os_months, "event": self.context["clinical"].os_event,
                              "high_group": (self.context["expression"].A > self.context["expression"].A.median()).astype(int)})
        high, low = frame.loc[frame.high_group == 1], frame.loc[frame.high_group == 0]
        expected = logrank_test(high.time, low.time, high.event, low.event).p_value
        self.assertAlmostEqual(result["log_rank_p_value"], expected)
        expected_hr = CoxPHFitter().fit(frame, "time", "event").hazard_ratios_["high_group"]
        self.assertAlmostEqual(result["hazard_ratio"], expected_hr)
        self.assertEqual(result["high_group_n"] + result["low_group_n"], 180)
        self.service.cache.clear()
        with patch.object(self.service, "_compute_survival", side_effect=AssertionError("should use disk cache")):
            self.assertEqual(self.service.survival(self.request), response)

    def test_low_event_survival_retains_p_and_curves_but_not_hr(self):
        self.context["clinical"]["os_event"] = 0
        self.context["clinical"].loc[:9, "os_event"] = 1
        result = self.service._compute_survival(self.request, self.context)
        self.assertIsNone(result["result"]["hazard_ratio"])
        self.assertIsNotNone(result["result"]["log_rank_p_value"])
        self.assertEqual(len(result["result"]["curves"]), 2)
        self.assertTrue(any("low-event" in warning for warning in result["warnings"]))

    def test_invalid_observations_are_excluded_consistently(self):
        self.context["clinical"].loc[0, "os_months"] = -1
        self.context["clinical"].loc[1, "os_event"] = 2
        self.context["expression"].loc[2, "A"] = np.inf
        self.context["clinical"].loc[3, "os_months"] = np.inf
        response = self.service._compute_survival(self.request, self.context)
        self.assertEqual(response["cohort_definition"]["patient_sample_count"], 176)

    def test_table_keeps_all_queries_and_matches_single_results(self):
        request = GeneSetAnalysisRequest(target_items=["A", "B", "CONSTANT", "MISSING"])
        with patch("app.services.gene_set_survival.analysis_service", self.service):
            table = query_survival_table(request, request.target_items, self.context)
        self.assertEqual([row["gene"] for row in table["results"]], request.target_items)
        self.assertEqual(table["tested_count"], 2)
        self.assertEqual(table["fdr_family_size"], 2)
        for row in table["results"][:2]:
            single = self.service.survival(SurvivalRequest(**row["request"]))
            for field in ["log_rank_p_value", "hazard_ratio", "hazard_ratio_ci", "high_group_n", "low_group_events"]:
                self.assertEqual(row[field], single["result"][field])
            self.assertIsNotNone(row["fdr"])
        for row in table["results"][2:]:
            self.assertEqual(row["status"], "unavailable")
            self.assertTrue(row["reason"])
            self.assertIsNone(row["fdr"])

    def test_cached_statistics_get_fresh_query_set_fdr(self):
        requests = [SurvivalRequest(target_items=[gene]) for gene in ["A", "B"]]
        entries = []
        for request, p_value in zip(requests, [.01, .03]):
            response = self.service._compute_survival(request, self.context)
            response["result"]["log_rank_p_value"] = p_value
            entries.append((request.model_dump(), {"response": response}))
        self.cache.put_many(entries, "fixture-v1", "precomputed")
        with patch("app.services.gene_set_survival.analysis_service", self.service):
            table = query_survival_table(GeneSetAnalysisRequest(target_items=["A", "B"]), ["A", "B"], self.context)
            subset = query_survival_table(GeneSetAnalysisRequest(target_items=["A", "MISSING"]), ["A", "MISSING"], self.context)
        self.assertEqual([row["fdr"] for row in table["results"]], [.02, .03])
        self.assertEqual(subset["results"][0]["fdr"], .01)
        self.assertEqual(table["cache_counts"]["precomputed"], 2)

    def test_context_change_cannot_reuse_broader_cohort(self):
        self.service.survival_cached(self.request, self.context)
        narrowed = copy.deepcopy(self.context)
        narrowed["clinical"] = narrowed["clinical"].iloc[:60]
        narrowed["expression"] = narrowed["expression"].iloc[:60]
        filtered = self.request.model_copy(update={"mutation_filters": {"TP53": "MUT"}})
        response, status = self.service.survival_cached(filtered, narrowed)
        self.assertEqual(status, "computed")
        self.assertEqual(response["cohort_definition"]["patient_sample_count"], 60)


if __name__ == "__main__":
    unittest.main()
