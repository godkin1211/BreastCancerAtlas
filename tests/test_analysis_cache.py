from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import duckdb

from app.services.analysis_cache import (
    ANALYSIS_CACHE_SCHEMA_VERSION,
    AnalysisResponseCache,
    canonical_cache_payload,
    is_cacheable_request,
    request_hash,
)


class AnalysisCacheTests(unittest.TestCase):
    def test_canonical_payload_normalizes_gene_and_dataset_order(self) -> None:
        payload = canonical_cache_payload(
            {
                "target_items": ["erbb2"],
                "datasets": ["METABRIC", "TCGA"],
                "mutation_filters": None,
            }
        )
        self.assertEqual(payload["target_items"], ["ERBB2"])
        self.assertEqual(payload["datasets"], ["TCGA", "METABRIC"])
        self.assertEqual(payload["mutation_filters"], {})

    def test_cacheability_is_limited_to_single_gene_unfiltered_requests(self) -> None:
        base = {
            "target_type": "gene",
            "target_items": ["ERBB2"],
            "mutation_filters": {},
            "include_full_results": False,
        }
        self.assertTrue(is_cacheable_request("correlation", base))
        self.assertFalse(is_cacheable_request("correlation", {**base, "include_full_results": True}))
        self.assertFalse(is_cacheable_request("correlation", {**base, "mutation_filters": {"TP53": "MUT"}}))
        self.assertFalse(is_cacheable_request("correlation", {**base, "target_type": "signature"}))
        self.assertFalse(is_cacheable_request("drug", base))

    def test_duckdb_response_lookup(self) -> None:
        request_payload = {
            "target_type": "gene",
            "target_items": ["ERBB2"],
            "datasets": ["TCGA", "METABRIC"],
            "mutation_filters": {},
            "include_full_results": False,
        }
        response_payload = {"result": {"cached": True}}
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "analysis_cache.duckdb"
            key = request_hash("correlation", request_payload)
            with duckdb.connect(str(path)) as connection:
                connection.execute(
                    """
                    create table analysis_response_cache (
                        endpoint varchar,
                        request_hash varchar,
                        request_json varchar,
                        response_json varchar,
                        target_gene varchar,
                        subtype varchar,
                        datasets varchar,
                        target_modality varchar,
                        method varchar,
                        built_at timestamptz,
                        schema_version varchar
                    )
                    """
                )
                connection.execute(
                    "insert into analysis_response_cache values (?, ?, ?, ?, ?, ?, ?, ?, ?, now(), ?)",
                    [
                        "correlation",
                        key,
                        json.dumps(canonical_cache_payload(request_payload), sort_keys=True),
                        json.dumps(response_payload, sort_keys=True),
                        "ERBB2",
                        "All",
                        "TCGA+METABRIC",
                        "gene_expression",
                        "pearson",
                        ANALYSIS_CACHE_SCHEMA_VERSION,
                    ],
                )
            with patch.dict("os.environ", {"BCDB_DISABLE_ANALYSIS_CACHE": ""}, clear=False):
                cache = AnalysisResponseCache(db_path=path)
                self.assertEqual(cache.get("correlation", request_payload), response_payload)


if __name__ == "__main__":
    unittest.main()
