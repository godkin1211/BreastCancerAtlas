from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

import duckdb
from pydantic import ValidationError

from app.api.schemas import GeneSetAnalysisRequest
from app.services.shared_tf import SharedTFEvidenceService


class SharedTFEvidenceTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / "relations.duckdb"
        with duckdb.connect(str(self.path)) as connection:
            connection.execute("""
                create table chip_atlas_tf_target_summary (
                    tf_gene varchar, target_gene varchar,
                    supporting_experiment_count integer, total_experiment_count integer,
                    max_binding_score double, source_url varchar,
                    genome_build varchar, tss_window_kb integer,
                    context_scope varchar, download_date varchar
                )
            """)
        self.service = SharedTFEvidenceService(self.path)

    def add_pairs(self, pairs: list[tuple[str, str, int]]) -> None:
        with duckdb.connect(str(self.path)) as connection:
            connection.executemany(
                "insert into chip_atlas_tf_target_summary values (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                [(tf, target, n, max(n, 100), 42.0, f"https://example.org/{tf}",
                  "hg38", 5, "generic_human", "2026-08-31") for tf, target, n in pairs],
            )

    def test_upstream_and_downstream_are_directional_and_independent(self) -> None:
        self.add_pairs([
            ("UP", "A", 2), ("UP", "B", 4), ("OTHER", "A", 99),
            ("A", "DOWN", 3), ("B", "DOWN", 5), ("A", "ONLY_A", 100),
        ])
        payload = self.service.lookup([" a ", "B", "A", "NO_DATA"])
        self.assertTrue(payload["available"])
        self.assertEqual(payload["query_genes"], ["A", "B", "NO_DATA"])
        self.assertEqual(payload["query_tfs"], ["A", "B"])
        self.assertEqual(payload["queries_without_tf_evidence"], ["NO_DATA"])
        self.assertEqual(payload["query_scope"], "all_requested_gene_symbols")
        for direction, gene in [("upstream", "UP"), ("downstream", "DOWN")]:
            rows = payload[direction]["results"]
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["gene"], gene)
            self.assertEqual(rows[0]["matched_queries"], ["A", "B"])
            self.assertEqual(rows[0]["matched_query_count"], 2)
            for pair in rows[0]["evidence"]:
                self.assertEqual(pair["tf_gene" if direction == "upstream" else "target_gene"], gene)
        json.dumps(payload, allow_nan=False)

    def test_duplicate_pairs_queries_and_experiments_do_not_inflate_support(self) -> None:
        self.add_pairs([("UP", "A", 100), ("UP", "A", 100), ("A", "DOWN", 90), ("A", "DOWN", 90)])
        payload = self.service.lookup(["A", "A", "B"])
        self.assertEqual(payload["upstream"]["results"], [])
        self.assertEqual(payload["downstream"]["status"], "insufficient_query_tfs")
        self.add_pairs([("UP", "B", 2), ("B", "DOWN", 1)])
        payload = self.service.lookup(["A", "B"])
        self.assertEqual(payload["upstream"]["results"][0]["pair_experiment_sum"], 102)
        self.assertEqual(payload["downstream"]["results"][0]["pair_experiment_sum"], 91)

    def test_shared_pairs_are_found_before_top_n_is_applied(self) -> None:
        self.add_pairs([
            ("A", "A_ONLY", 100), ("B", "B_ONLY", 100),
            ("A", "COMMON_LOW", 1), ("B", "COMMON_LOW", 1),
            ("A", "COMMON_HIGH", 2), ("B", "COMMON_HIGH", 2),
            ("A", "COVERAGE_FIRST", 1), ("B", "COVERAGE_FIRST", 1), ("C", "COVERAGE_FIRST", 1),
        ])
        payload = self.service.lookup(["A", "B", "C"], limit=1)
        self.assertEqual(payload["downstream"]["total_count"], 3)
        self.assertEqual(payload["downstream"]["returned_count"], 1)
        self.assertEqual(payload["downstream"]["results"][0]["gene"], "COVERAGE_FIRST")
        full = self.service.lookup(["A", "B", "C"])
        self.assertEqual([row["gene"] for row in full["downstream"]["results"]],
                         ["COVERAGE_FIRST", "COMMON_HIGH", "COMMON_LOW"])

    def test_two_query_tfs_without_common_targets_is_not_insufficient_tfs(self) -> None:
        self.add_pairs([("A", "X", 2), ("B", "Y", 2), ("B", "X", 0)])
        payload = self.service.lookup(["A", "B"])
        self.assertEqual(payload["query_tfs"], ["A", "B"])
        self.assertEqual(payload["downstream"]["status"], "no_shared_matches")
        self.assertEqual(payload["downstream"]["results"], [])

    def test_upstream_can_be_found_when_no_queries_have_tf_evidence(self) -> None:
        self.add_pairs([("UP", "A", 2), ("UP", "B", 3)])
        payload = self.service.lookup(["A", "B"])
        self.assertEqual(payload["upstream"]["total_count"], 1)
        self.assertEqual(payload["query_tfs"], [])
        self.assertEqual(payload["downstream"]["status"], "insufficient_query_tfs")

    def test_source_backed_self_binding_is_not_discarded_or_invented(self) -> None:
        self.add_pairs([("A", "A", 2), ("B", "A", 2)])
        payload = self.service.lookup(["A", "B"])
        self.assertEqual(payload["upstream"]["results"], [])
        self.assertEqual(payload["downstream"]["results"][0]["gene"], "A")
        self.assertEqual(payload["downstream"]["results"][0]["matched_query_count"], 2)

    def test_missing_database_or_table_reports_unavailable_not_no_matches(self) -> None:
        missing = SharedTFEvidenceService(Path(self.temp.name) / "missing.duckdb").lookup(["A", "B"])
        with duckdb.connect(str(self.path)) as connection:
            connection.execute("drop table chip_atlas_tf_target_summary")
        no_table = self.service.lookup(["A", "B"])
        for payload in [missing, no_table]:
            self.assertFalse(payload["available"])
            self.assertTrue(payload["warnings"])
            self.assertEqual(payload["upstream"]["status"], "unavailable")
            self.assertEqual(payload["downstream"]["status"], "unavailable")

    def test_empty_inputs_and_bound_query_parameters_are_safe(self) -> None:
        self.add_pairs([("A", "X", 1)])
        for queries in [[], [" "], ["A", "B'); DROP TABLE chip_atlas_tf_target_summary; --"]]:
            payload = self.service.lookup(queries)
            self.assertTrue(payload["available"])
            self.assertEqual(payload["upstream"]["results"], [])
        self.assertEqual(self.service.lookup(["A", "B"])["available_tfs"], ["A"])

    def test_request_limit_is_bounded(self) -> None:
        self.assertEqual(GeneSetAnalysisRequest(target_items=["A", "B"]).shared_tf_limit, 100)
        for limit in [0, 501]:
            with self.assertRaises(ValidationError):
                GeneSetAnalysisRequest(target_items=["A", "B"], shared_tf_limit=limit)


if __name__ == "__main__":
    unittest.main()
