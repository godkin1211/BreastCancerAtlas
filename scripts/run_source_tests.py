"""Run the explicit, research-data-independent Python checks from any directory."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
TEST_MODULES = (
    "test_analysis_cache",
    "test_chip_atlas_import",
    "test_chip_atlas_expansion",
    "test_frontend_network_shapes",
    "test_multi_target_limits",
    "test_prefix_deployment",
    "test_semantic_contracts",
    "test_pairwise_spearman",
    "test_shared_tf",
    "test_shared_rbp",
    "test_survival_results",
)


def main() -> int:
    sys.path[:0] = [str(ROOT), str(ROOT / "tests")]
    suite = unittest.TestSuite(
        unittest.defaultTestLoader.loadTestsFromName(name) for name in TEST_MODULES
    )
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    raise SystemExit(main())
