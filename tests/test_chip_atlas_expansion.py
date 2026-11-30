from io import BytesIO
import gzip
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from urllib.error import HTTPError

from scripts.expand_chip_atlas_targets import import_all


class ChipAtlasExpansionTests(unittest.TestCase):
    def test_only_explicit_upstream_404_can_be_recorded_as_unavailable(self):
        def request(url, **kwargs):
            if url.endswith('.json'):
                return BytesIO(b'{"hg38": ["STAT1", "NFKB1"]}')
            if 'STAT1.' in url:
                raise RuntimeError('source unavailable') from HTTPError(url, 404, 'Not Found', {}, None)
            return BytesIO(b'Target_genes\tTF|Average\tSRX1|cell\nGENE1\t10\t10\n')

        with tempfile.TemporaryDirectory() as temp:
            with patch('scripts.expand_chip_atlas_targets._request', side_effect=request):
                result = import_all(Path(temp), allow_unavailable=True)
            self.assertEqual(result['source_antigen_count'], 2)
            self.assertEqual(result['antigen_count'], 1)
            self.assertEqual(result['unavailable_antigens'][0]['antigen'], 'STAT1')
            self.assertEqual(result['unavailable_antigens'][0]['http_status'], 404)

    def test_server_errors_still_block_publication_when_unavailable_is_allowed(self):
        def request(url, **kwargs):
            if url.endswith('.json'):
                return BytesIO(b'{"hg38": ["STAT1"]}')
            raise RuntimeError('server error') from HTTPError(url, 503, 'Unavailable', {}, None)

        with tempfile.TemporaryDirectory() as temp:
            with patch('scripts.expand_chip_atlas_targets._request', side_effect=request):
                with self.assertRaisesRegex(RuntimeError, 'Active source unchanged'):
                    import_all(Path(temp), allow_unavailable=True)
            self.assertFalse((Path(temp) / 'manifest.expanded.json').exists())

    def test_source_wide_import_is_resumable_and_preserves_active_snapshot(self):
        calls = []

        def request(url, **kwargs):
            calls.append(url)
            if url.endswith('.json'):
                return BytesIO(json.dumps({'hg38': ['STAT1', 'NFKB1'], 'hg19': ['OTHER']}).encode())
            return BytesIO(b'Target_genes\tTF|Average\tSRX1|cell\tSTRING\nGENE1\t10\t10\t999\nGENE2\t0\t0\t999\n')

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            active = root / 'manifest.json'
            active.write_text('old snapshot')
            with patch('scripts.expand_chip_atlas_targets._request', side_effect=request):
                result = import_all(root, workers=2, snapshot='2026-09-30')
            self.assertEqual(result['antigen_count'], 2)
            self.assertEqual(result['target_row_count'], 2)
            self.assertEqual(result['selection_mode'], 'all_available_target_genes_antigens')
            self.assertEqual({r['antigen'] for r in result['antigens']}, {'STAT1', 'NFKB1'})
            with gzip.open(root / 'tf_target_summary.expanded.tsv.gz', 'rt') as handle:
                lines = handle.readlines()
            self.assertEqual(len(lines), 3)  # One header across all concatenated gzip members.
            self.assertEqual(active.read_text(), 'old snapshot')
            with patch('scripts.expand_chip_atlas_targets._request', side_effect=AssertionError('unexpected network call')):
                resumed = import_all(root, workers=2, snapshot='2026-09-30')
            self.assertEqual(resumed['antigens'], result['antigens'])

    def test_failure_does_not_publish_partial_data_and_retry_reuses_successes(self):
        def request(url, **kwargs):
            if url.endswith('.json'):
                return BytesIO(b'{"hg38": ["STAT1", "NFKB1"]}')
            if 'STAT1.' in url:
                raise RuntimeError('temporary failure')
            return BytesIO(b'Target_genes\tTF|Average\tSRX1|cell\nGENE1\t10\t10\n')

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            with patch('scripts.expand_chip_atlas_targets._request', side_effect=request):
                with self.assertRaisesRegex(RuntimeError, 'Active source unchanged'):
                    import_all(root, snapshot='2026-09-30')
            self.assertFalse((root / 'manifest.expanded.json').exists())
            failures = json.loads((root / 'checkpoints/2026-09-30/failures.json').read_text())
            self.assertEqual(failures[0]['antigen'], 'STAT1')
            with patch('scripts.expand_chip_atlas_targets._request', return_value=BytesIO(
                b'Target_genes\tTF|Average\tSRX1|cell\nGENE1\t10\t10\n'
            )) as retry:
                result = import_all(root, snapshot='2026-09-30')
            self.assertEqual(retry.call_count, 1)
            self.assertEqual(result['antigen_count'], 2)


if __name__ == '__main__':
    unittest.main()
