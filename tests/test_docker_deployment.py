import hashlib
import json
import os
from pathlib import Path
import tarfile
import tempfile
import unittest
import zipfile
from unittest.mock import patch

from scripts.package_deployment import collect_files, package
from app.services.survival_cache import SurvivalResultCache

ROOT = Path(__file__).resolve().parents[1]


class DockerDeploymentTests(unittest.TestCase):
    def test_runtime_inventory_excludes_secrets_backups_and_mutable_caches(self):
        files = [str(p.relative_to(ROOT)) for p in collect_files(ROOT)]
        self.assertIn('artifacts/relationships.duckdb', files)
        self.assertIn('artifacts/parquet/tp53_variant_events.parquet', files)
        self.assertIn('data/chip_atlas/manifest.json', files)
        for name in files:
            self.assertNotIn('node_modules', name)
            self.assertNotIn('__pycache__', name)
            self.assertNotIn('server_logs', name)
            self.assertNotIn('before-chipatlas', name)
            self.assertNotIn('survival_results.sqlite', name)
            self.assertNotEqual(Path(name).name, '.env')

    def test_archive_checksums_permissions_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / 'example.txt'
            source.write_text('portable data')
            source.chmod(0o600)
            output = root / 'output.tar.gz'
            with patch('scripts.package_deployment.collect_files', return_value=[source]):
                package(root, output)
                with self.assertRaises(FileExistsError):
                    package(root, output)
            with tarfile.open(output) as archive:
                info = archive.getmember('breast-cancer-atlas/example.txt')
                self.assertEqual(info.mode, 0o644)
                content = archive.extractfile(info).read()
                checksums = archive.extractfile('breast-cancer-atlas/SHA256SUMS').read().decode()
                self.assertIn(hashlib.sha256(content).hexdigest() + '  example.txt', checksums)
                manifest = json.load(archive.extractfile('breast-cancer-atlas/DEPLOYMENT-MANIFEST.json'))
                self.assertFalse(manifest['images_included'])

    def test_cache_path_override_does_not_change_explicit_paths(self):
        with patch.dict(os.environ, {'BCDB_SURVIVAL_CACHE_PATH': '/cache/results.sqlite3'}):
            self.assertEqual(SurvivalResultCache().path, Path('/cache/results.sqlite3'))
            self.assertEqual(SurvivalResultCache(Path('/tmp/custom.sqlite3')).path, Path('/tmp/custom.sqlite3'))

    def test_missing_required_asset_fails_package(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / 'deploy').mkdir()
            (root / 'deploy/runtime-files.json').write_text(json.dumps({'required': ['data/missing.csv'], 'optional': []}))
            with self.assertRaisesRegex(ValueError, 'Missing or unsafe'):
                collect_files(root)

    def test_zip_review_payloads_are_checksum_verified(self):
        from scripts.package_deployment import REVIEW_FILES
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            review = root / "review"
            review.mkdir()
            for name in REVIEW_FILES:
                (review / name).write_text(name)
            (review / ".env").write_text("local-only")
            output = root / "website.zip"
            with patch("scripts.package_deployment.collect_files", return_value=[]):
                package(root, output, review_dir=review)
            with zipfile.ZipFile(output) as archive:
                prefix = "breast-cancer-atlas/"
                self.assertIsNone(archive.testzip())
                entries = archive.read(prefix + "SHA256SUMS").decode().splitlines()
                self.assertEqual(len(entries), len(REVIEW_FILES))
                for row in entries:
                    digest, name = row.split("  ", 1)
                    self.assertEqual(hashlib.sha256(archive.read(prefix + name)).hexdigest(), digest)
                self.assertNotIn(prefix + "review/.env", archive.namelist())


if __name__ == '__main__':
    unittest.main()
