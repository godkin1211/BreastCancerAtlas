from __future__ import annotations

import json
from pathlib import Path
import unittest

import duckdb
import numpy as np
import pandas as pd

from app.core.config import settings
from app.services.data_loader import data_loader


class DataRefresh20260820Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.catalog = data_loader.load(force_reload=True)
        cls.manifest_path = settings.processed_dir / "source_bundle_20260820_manifest.json"
        cls.manifest = json.loads(cls.manifest_path.read_text(encoding="utf-8"))

    def test_bundle_checksums_and_identity_are_recorded(self) -> None:
        self.assertEqual(self.manifest["bundle_id"], "20260820_TCGA_METABRIC_CCLE")
        self.assertEqual(len(self.manifest["archive_sha256"]), 3)
        self.assertTrue(
            self.manifest["outputs"]["verified_unchanged"]["Full_Gene_List.csv"][
                "matches_bundle"
            ]
        )

    def test_refreshed_expression_dimensions(self) -> None:
        self.assertEqual(self.catalog.patients["TCGA"].expression.shape, (1082, 20511))
        self.assertEqual(self.catalog.patients["METABRIC"].expression.shape, (1904, 20385))
        self.assertEqual(self.catalog.cell_lines.expression.shape, (30, 19209))

    def test_active_drug_matrix_is_prism_auc(self) -> None:
        matrix = self.catalog.cell_lines.drug_sensitivity
        self.assertEqual(matrix.shape, (30, 1546))
        self.assertTrue(all("(PRISM:" in str(column) for column in matrix.columns))
        self.assertFalse(any("(CTRP:" in str(column) for column in matrix.columns))
        self.assertGreaterEqual(float(np.nanmin(matrix.to_numpy())), 0.0)
        self.assertEqual(self.catalog.drug_metadata.shape[0], 1546)

    def test_dependency_metrics_remain_separate(self) -> None:
        chronos = self.catalog.cell_lines.dependency_scores
        probability = pd.read_parquet(
            settings.processed_dir / "parquet" / "depmap_crispr_dependency_probability.parquet"
        )
        rnai = pd.read_parquet(
            settings.processed_dir / "parquet" / "depmap_rnai_d2_gene_effect.parquet"
        )
        self.assertLess(float(np.nanmin(chronos.to_numpy())), 0.0)
        self.assertGreaterEqual(float(np.nanmin(probability.to_numpy())), 0.0)
        self.assertLessEqual(float(np.nanmax(probability.to_numpy())), 1.0)
        self.assertEqual(probability.shape, (53, 18531))
        self.assertEqual(rnai.shape, (74, 17309))

    def test_relationship_database_uses_only_prism_drug_evidence(self) -> None:
        with duckdb.connect(str(settings.processed_dir / "relationships.duckdb"), read_only=True) as connection:
            sources = connection.execute(
                "select distinct evidence_source from ccle_gene_drug_activity"
            ).fetchall()
            ctrp_count = connection.execute(
                "select count(*) from ccle_gene_drug_activity where drug_name like '%(CTRP:%'"
            ).fetchone()[0]
        self.assertEqual(sources, [("PRISM Repurposing 20Q2",)])
        self.assertEqual(ctrp_count, 0)


if __name__ == "__main__":
    unittest.main()
