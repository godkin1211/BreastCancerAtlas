from pathlib import Path
import tempfile
import unittest

import duckdb
from pydantic import ValidationError

from app.api.schemas import SourceNetworkRequest
from app.services.source_network import SourceNetworkService


class SourceNetworkTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / 'network.duckdb'
        self.service = SourceNetworkService(self.path)
        with duckdb.connect(str(self.path)) as db:
            db.execute('create table string_gene_interactions (gene_a varchar, gene_b varchar, combined_score double, protein_pair_count integer, has_physical_support boolean)')
            db.executemany('insert into string_gene_interactions values (?,?,?,1,false)',
                [('A','B',900), ('A','SHARED',10), ('B','SHARED',10)] + [('A',f'ONE{i}',999) for i in range(15)])
            db.execute('create table chip_atlas_tf_target_summary (tf_gene varchar, target_gene varchar, supporting_experiment_count integer, genome_build varchar, tss_window_kb integer, context_scope varchar)')
            db.executemany("insert into chip_atlas_tf_target_summary values (?,?,?,'hg38',5,'generic human')", [
                ('UP','A',2), ('UP','B',3), ('A','DOWN',2), ('B','DOWN',4), ('A','B',1), ('ZERO','A',0)])
            db.execute('create table knocktf_tf_target_summary (tf_gene varchar,target_gene varchar,best_corrected_p double,experiment_count integer,mean_log2fc double,up_count integer,down_count integer)')
            db.executemany('insert into knocktf_tf_target_summary values (?,?,?,2,1,2,0)', [
                ('TF','A',.01), ('TF','B',.04), ('BAD','A',.8), ('BAD','B',None), ('A','RESP',.02), ('B','RESP',.03)])
            db.execute('create table rna_protein_interaction_edges (rna_symbol varchar, protein_gene varchar, score double, evidence_source varchar, evidence_summary varchar)')
            db.executemany("insert into rna_protein_interaction_edges values (?,?,1,?,'record')", [
                ('A','X','RNAInter_RP'), ('A','X','RNAInter_RP'), ('B','X','RNAInter_RP'),
                ('A','Y','ENCORI_RP'), ('B','Y','ENCORI_RP'),
                ('RNA','A','NPInter'), ('RNA','B','NPInter')])

    def lookup(self, **options):
        return self.service.lookup(SourceNetworkRequest(target_items=['A','B','MISSING'], **options))

    def test_among_keeps_inputs_and_no_external_nodes(self):
        p = self.lookup()
        self.assertTrue(p['available'])
        self.assertEqual([n['id'] for n in p['nodes']], ['A','B','MISSING'])
        self.assertEqual([(e['source'], e['target']) for e in p['edges']], [('A','B')])
        self.assertEqual(p['nodes'][-1]['degree'], 0)
        self.assertEqual(p['total_partner_count'], 0)
        self.assertFalse(p['edges'][0]['directed'])

    def test_200_inputs_are_retained_in_network(self):
        genes = ['A', 'B'] + [f'GENE{i}' for i in range(198)]
        p = self.service.lookup(SourceNetworkRequest(target_items=genes))
        self.assertTrue(p['available'])
        self.assertEqual(len(p['nodes']), 200)
        self.assertEqual(p['query_genes'], genes)

    def test_overlap_before_limit_and_full_export(self):
        p = self.lookup(view='partners', partner_limit=10)
        self.assertEqual(p['total_partner_count'], 16)
        self.assertEqual(p['shown_partner_count'], 10)
        self.assertEqual(p['partners'][0]['id'], 'SHARED')
        self.assertEqual(p['partners'][0]['matched_query_count'], 2)
        p = self.lookup(view='partners', shared_only=True, partner_limit=10)
        self.assertEqual(p['eligible_partner_count'], 1)
        self.assertEqual(p['total_partner_count'], 16)
        self.assertEqual([n['id'] for n in p['partners']], ['SHARED'])
        full = self.lookup(view='partners', partner_limit=10, include_full_results=True)
        self.assertEqual(full['shown_partner_count'], 16)
        self.assertEqual(full['total_edge_count'], len(full['edges']))

    def test_chip_direction_and_positive_support(self):
        up = self.lookup(source='ChIP-Atlas',view='partners',direction='upstream', shared_only=True)
        down = self.lookup(source='ChIP-Atlas',view='partners',direction='downstream', shared_only=True)
        self.assertEqual([n['id'] for n in up['partners']], ['UP'])
        self.assertEqual([n['id'] for n in down['partners']], ['DOWN'])
        self.assertTrue(all(e['directed'] for e in up['edges']))
        self.assertIn(('UP','A'), [(e['source'],e['target']) for e in up['edges']])

    def test_knocktf_is_perturbation_with_explicit_cutoff(self):
        p = self.lookup(source='KnockTF',view='partners',direction='upstream')
        self.assertEqual([n['id'] for n in p['partners']], ['TF'])
        self.assertTrue(all(e['score'] <= .05 for e in p['edges']))
        self.assertIn('not direct binding', p['interpretation'])

    def test_rna_protein_sources_never_mix_and_roles_not_arrows(self):
        for source, expected in [('RNAInter','X'),('ENCORI','Y')]:
            p = self.lookup(source=source,view='partners',direction='input_rna',shared_only=True)
            self.assertEqual([n['id'] for n in p['partners']], [expected])
            self.assertTrue(all(e['evidence_source'] == source and not e['directed'] for e in p['edges']))
            self.assertEqual(p['partners'][0]['matched_query_count'],2)
            self.assertEqual(p['edges'][0]['source_role'],'RNA')
        p = self.lookup(source='NPInter',view='partners',direction='input_protein',shared_only=True)
        self.assertEqual([n['id'] for n in p['partners']],['RNA'])
        self.assertEqual(p['edges'][0]['source'], 'RNA')

    def test_empty_unavailable_and_invalid_are_distinct(self):
        self.assertEqual(self.lookup(source='ENCORI')['status'], 'no_matches')
        self.assertEqual(self.lookup(source='IntAct')['status'], 'unavailable')
        with self.assertRaises(ValueError):
            self.lookup(source='ChIP-Atlas',view='partners',direction='both')
        with self.assertRaises(ValueError):
            self.service.lookup(SourceNetworkRequest(target_items=['A',' A ']))
        with self.assertRaises(ValidationError):
            SourceNetworkRequest(target_items=['A','B'], source='INVALID')


if __name__ == '__main__':
    unittest.main()
