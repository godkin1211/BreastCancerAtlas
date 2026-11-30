import unittest
from types import SimpleNamespace
from unittest.mock import patch

import pandas as pd

from app.api.schemas import BrowseSubtypeResponse
from app.services.browse import BrowseService


class BrowseSourcesTests(unittest.TestCase):
    def setUp(self):
        clinical = pd.DataFrame({'canonical_subtype': ['LumA', 'Basal-like', 'HER2']}, index=['p1', 'p2', 'p3'])
        patient = SimpleNamespace(clinical=clinical,
            expression=pd.DataFrame({'G': [2., 8.]}, index=['p1', 'p2']),
            proteomics=pd.DataFrame({'P': [7.]}, index=['p3']))
        cells = SimpleNamespace(
            metadata=pd.DataFrame({'canonical_subtype': ['LumA', 'Basal-like', 'HER2']}, index=['c1', 'c2', 'not_measured']),
            expression=pd.DataFrame({'C': [3., 9.]}, index=['c1', 'c2']),
            dependency_metadata=pd.DataFrame({'canonical_subtype': ['LumA', 'Basal-like', 'HER2']}, index=['d1', 'd2', 'd3']),
            dependency_scores=pd.DataFrame({'D': [-1., -.2, .1]}, index=['d1', 'd2', 'd3']))
        self.catalog = SimpleNamespace(patients={'TCGA': patient, 'METABRIC': patient}, cell_lines=cells)
        self.loader = patch('app.services.browse.data_loader.get_catalog', return_value=self.catalog)
        self.loader.start()
        self.addCleanup(self.loader.stop)
        self.service = BrowseService()

    def query(self, source, modality, subtype='All'):
        result = self.service.subtype_summary(dataset=source, target_modality=modality, subtype=subtype, limit=3)
        BrowseSubtypeResponse.model_validate(result)
        return result

    def test_source_specific_content_and_measured_composition(self):
        for source, modality, key, n, gene in [
            ('TCGA', 'gene_expression', 'tcga_expression', 2, 'G'),
            ('TCGA', 'protein_expression', 'tcga_protein', 1, 'P'),
            ('METABRIC', 'gene_expression', 'metabric_expression', 2, 'G'),
            ('CCLE', 'gene_expression', 'ccle_expression', 2, 'C'),
            ('DEPMAP', 'dependency', 'depmap_chronos', 3, 'D'),
        ]:
            with self.subTest(source=source, modality=modality):
                result = self.query(source, modality)
                self.assertEqual(len(result['subtype_distributions']), 1)
                distribution = result['subtype_distributions'][0]
                self.assertEqual((distribution['source_key'], distribution['total_count']), (key, n))
                if source == 'DEPMAP':
                    self.assertIsNone(result['expression'])
                    self.assertEqual(result['dependency']['strongest_dependency'][0]['gene_symbol'], gene)
                else:
                    self.assertIsNone(result['dependency'])
                    self.assertEqual(result['expression']['highest'][0]['gene_symbol'], gene)

    def test_subtype_filters_rankings_not_composition(self):
        ccle = self.query('CCLE', 'gene_expression', 'LumA')
        self.assertEqual(ccle['expression']['sample_count'], 1)
        self.assertEqual(ccle['expression']['highest'][0]['median_expression'], 3.)
        self.assertEqual(ccle['subtype_distributions'][0]['total_count'], 2)
        depmap = self.query('DepMap', 'dependency', 'Basal-like')
        self.assertEqual(depmap['dependency']['cell_line_count'], 1)
        self.assertEqual(depmap['dependency']['strongest_dependency'][0]['median_chronos_score'], -.2)
        self.assertEqual(depmap['subtype_distributions'][0]['total_count'], 3)

    def test_unsupported_pairs_fail_instead_of_silently_using_tcga(self):
        for source, modality in [('CCLE', 'protein_expression'), ('METABRIC', 'protein_expression'), ('DEPMAP', 'gene_expression'), ('TCGA', 'dependency'), ('unknown', 'gene_expression')]:
            with self.subTest(source=source, modality=modality), self.assertRaises(ValueError):
                self.query(source, modality)

    def test_only_requested_analysis_is_computed_and_empty_context_is_explicit(self):
        with patch.object(self.service, '_dependency_extremes', side_effect=AssertionError('Unrelated analysis')):
            result = self.query('CCLE', 'gene_expression', 'Normal')
            self.assertEqual(result['expression']['sample_count'], 0)
            self.assertTrue(result['warnings'])
        with patch.object(self.service, '_expression_extremes', side_effect=AssertionError('Unrelated analysis')):
            self.assertIsNone(self.query('DEPMAP', 'dependency')['expression'])
