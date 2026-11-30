import json
from pathlib import Path
import tempfile
import unittest

import duckdb

from app.services.shared_rbp import SharedRBPEvidenceService


class SharedRBPTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / 'relations.duckdb'
        with duckdb.connect(str(self.path)) as db:
            db.execute('''create table rna_protein_interactions (
                rna_symbol varchar, protein_gene varchar, evidence_count integer,
                evidence_sources varchar, evidence_summary varchar)''')
            db.executemany('insert into rna_protein_interactions values (?, ?, ?, ?, ?)', [
                ('A', 'SHARED', 3, 'RNAInter_RP; ENCORI_RP', 'example'),
                ('B', 'SHARED', 2, 'ENCORI_RP', None),
                ('A', 'SINGLE', 100, 'RNAInter_RP', None),
                ('A', 'SINGLE', 100, 'RNAInter_RP', None),
                ('REVERSE', 'A', 5, 'NPInter', None),
                ('REVERSE', 'B', 5, 'NPInter', None),
                ('A', 'COVERAGE', 1, 'NPInter', None),
                ('B', 'COVERAGE', 1, 'NPInter', None),
                ('C', 'COVERAGE', 1, 'NPInter', None),
            ])
        self.service = SharedRBPEvidenceService(self.path)

    def test_distinct_queries_direction_sources_and_counts(self):
        result = self.service.lookup([' a ', 'B', 'A', 'NO_PROFILE'])
        self.assertTrue(result['available'])
        self.assertEqual(result['query_genes'], ['A', 'B', 'NO_PROFILE'])
        self.assertEqual([row['protein_gene'] for row in result['results']], ['SHARED', 'COVERAGE'])
        row = result['results'][0]
        self.assertEqual(row['matched_queries'], ['A', 'B'])
        self.assertEqual(row['matched_query_count'], 2)
        self.assertEqual(row['evidence_count'], 5)
        self.assertEqual(row['source_count'], 2)
        self.assertNotIn('SHARED', result['query_genes'])
        self.assertEqual(row['evidence'][0]['rna_symbol'], 'A')
        json.dumps(result, allow_nan=False)

    def test_limit_after_sharing_and_coverage_before_sources(self):
        result = self.service.lookup(['A', 'B', 'C'], limit=1)
        self.assertEqual(result['total_count'], 2)
        self.assertEqual(result['returned_count'], 1)
        self.assertEqual(result['results'][0]['protein_gene'], 'COVERAGE')
        edges = {(row['source'], row['target']): row for row in result['pairwise_edges']}
        self.assertEqual(edges[('A', 'B')]['shared_rbp_count'], 2)
        self.assertEqual(edges[('A', 'B')]['shared_rbps'], ['COVERAGE', 'SHARED'])
        self.assertEqual(edges[('A', 'C')]['shared_rbps'], ['COVERAGE'])
        self.assertEqual(edges[('B', 'C')]['shared_rbp_count'], 1)
        self.assertEqual(len(edges), 3)
        self.assertEqual(result['pairwise_edges'], self.service.lookup(['A', 'B', 'C'], limit=100)['pairwise_edges'])

    def test_duplicates_are_not_shared_and_missing_is_distinct(self):
        self.assertEqual(self.service.lookup(['A', 'A'])['status'], 'no_shared_matches')
        self.assertEqual(self.service.lookup(['UNKNOWN', 'OTHER'])['status'], 'no_shared_matches')
        result = SharedRBPEvidenceService(self.path.parent / 'missing').lookup(['A', 'B'])
        self.assertFalse(result['available'])
        self.assertEqual(result['status'], 'unavailable')
        self.assertTrue(result['warnings'])
        self.assertEqual(result['pairwise_edges'], [])
        with duckdb.connect(str(self.path)) as db:
            db.execute('drop table rna_protein_interactions')
        self.assertEqual(self.service.lookup(['A', 'B'])['status'], 'unavailable')


if __name__ == '__main__':
    unittest.main()
