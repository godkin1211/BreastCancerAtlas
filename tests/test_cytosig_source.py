from __future__ import annotations

import hashlib
import unittest
from pathlib import Path


class CytoSigSourceTests(unittest.TestCase):
    def test_pinned_signature_matrix_checksum_and_dimensions(self) -> None:
        source = (
            Path(__file__).resolve().parents[1]
            / "data"
            / "omnipath_cytosig_signature.tsv"
        )
        self.assertTrue(source.exists())
        self.assertEqual(
            hashlib.sha256(source.read_bytes()).hexdigest(),
            "60a3152afe429a7dbb41fa0597ab9730141ce858af16a35f7063e64bfc239bde",
        )
        with source.open("r", encoding="utf-8") as handle:
            header = next(handle).rstrip("\n\r").split("\t")
            gene_count = sum(1 for line in handle if line.strip())
        self.assertEqual(len(header), 43)
        self.assertEqual(gene_count, 4_881)
