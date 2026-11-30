from __future__ import annotations

from io import BytesIO
import unittest

from scripts.import_chip_atlas_targets import parse_target_tsv


class ChipAtlasImportTests(unittest.TestCase):
    def test_parser_excludes_string_and_summarizes_positive_experiments(self) -> None:
        source = BytesIO(
            (
                "Target_genes\tESR1|Average\tSRX1|MCF-7\tSRX2|T-47D\tSTRING\n"
                "GREB1\t100.5\t40\t60\t999\n"
                "RARA\t50\t0\t25\t800\n"
                "STRING_ONLY\t20\t0\t0\t500\n"
            ).encode("utf-8")
        )

        parsed = parse_target_tsv(
            source,
            antigen="ESR1",
            genome_build="hg38",
            tss_window_kb=5,
            source_url="https://example.test/ESR1.5.tsv",
            download_date="2026-08-31",
        )

        self.assertEqual(parsed.total_experiment_count, 2)
        self.assertEqual([row["target_gene"] for row in parsed.rows], ["GREB1", "RARA"])
        self.assertEqual(parsed.rows[0]["supporting_experiment_count"], 2)
        self.assertEqual(parsed.rows[0]["mean_positive_binding_score"], 50.0)
        self.assertEqual(parsed.rows[0]["max_binding_score"], 60.0)
        self.assertEqual(parsed.rows[1]["supporting_experiment_count"], 1)
        self.assertEqual(parsed.rows[1]["source_average_score"], 50.0)
        self.assertEqual(len(parsed.source_sha256), 64)

    def test_parser_rejects_files_without_experiment_columns(self) -> None:
        source = BytesIO(
            b"Target_genes\tESR1|Average\tSTRING\nGREB1\t100\t900\n"
        )

        with self.assertRaisesRegex(ValueError, "No experiment columns"):
            parse_target_tsv(
                source,
                antigen="ESR1",
                genome_build="hg38",
                tss_window_kb=5,
                source_url="https://example.test/ESR1.5.tsv",
                download_date="2026-08-31",
            )


if __name__ == "__main__":
    unittest.main()
