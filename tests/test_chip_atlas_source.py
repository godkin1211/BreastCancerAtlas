from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
import unittest


class ChipAtlasSourceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.source_dir = Path(__file__).resolve().parents[1] / "data" / "chip_atlas"
        cls.summary_path = cls.source_dir / "tf_target_summary.tsv.gz"
        cls.manifest = json.loads(
            (cls.source_dir / "manifest.json").read_text(encoding="utf-8")
        )

    def test_summary_matches_manifest(self) -> None:
        with self.summary_path.open("rb") as source_handle:
            observed_sha256 = hashlib.file_digest(source_handle, "sha256").hexdigest()
        self.assertEqual(observed_sha256, self.manifest["output_sha256"])
        self.assertEqual(self.manifest["antigen_count"], len(self.manifest["antigens"]))
        self.assertEqual(self.manifest["target_row_count"], sum(row["target_row_count"] for row in self.manifest["antigens"]))
        self.assertEqual(self.manifest["selection_mode"], "all_available_target_genes_antigens")
        index = json.loads((self.source_dir / 'target_genes_analysis.json').read_text())
        imported = {row['antigen'] for row in self.manifest['antigens']}
        unavailable = {row['antigen'] for row in self.manifest.get('unavailable_antigens', [])}
        self.assertFalse(imported & unavailable)
        self.assertEqual(imported | unavailable, set(index['hg38']))
        self.assertEqual(self.manifest["genome_build"], "hg38")
        self.assertEqual(self.manifest["tss_window_kb"], 5)

    def test_summary_has_normalized_schema_without_string_column(self) -> None:
        with gzip.open(self.summary_path, "rt", encoding="utf-8", newline="") as handle:
            header = handle.readline().rstrip("\r\n").split("\t")
            row_count = sum(1 for line in handle if line.strip())
        self.assertNotIn("STRING", header)
        self.assertIn("supporting_experiment_count", header)
        self.assertIn("mean_positive_binding_score", header)
        self.assertEqual(row_count, self.manifest["target_row_count"])


if __name__ == "__main__":
    unittest.main()
