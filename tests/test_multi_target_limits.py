import json
from pathlib import Path
import unittest

from pydantic import ValidationError

from app.api.schemas import EvidenceAnnotationRequest, GeneSetAnalysisRequest, SourceNetworkRequest


class MultiTargetLimitTests(unittest.TestCase):
    def test_200_accepted_and_201_rejected_across_downstream_requests(self):
        for model, field in [(GeneSetAnalysisRequest, 'target_items'),
                             (SourceNetworkRequest, 'target_items'),
                             (EvidenceAnnotationRequest, 'genes')]:
            with self.subTest(model=model.__name__):
                genes = [f'GENE{i}' for i in range(200)]
                self.assertEqual(len(getattr(model(**{field: genes}), field)), 200)
                with self.assertRaises(ValidationError):
                    model(**{field: genes + ['GENE200']})

    def test_semantic_and_frontend_limits_match(self):
        root = Path(__file__).resolve().parents[1]
        for file, field in [('gene_set_request', 'target_items'), ('evidence_annotation_request', 'genes'),
                            ('source_network_response', 'query_genes')]:
            schema = json.loads((root / 'semantic/schema' / f'{file}.json').read_text())
            self.assertEqual(schema['properties'][field]['maxItems'], 200)
        frontend = (root / 'frontend/src/ExplorerApp.jsx').read_text()
        self.assertIn('isMultiGene && targets.length > 200', frontend)
        self.assertIn('Enter 2–200 gene', frontend)
        self.assertIn('].slice(0, 200)', frontend)
        self.assertNotIn('].slice(0, 150)', frontend)


if __name__ == '__main__':
    unittest.main()
