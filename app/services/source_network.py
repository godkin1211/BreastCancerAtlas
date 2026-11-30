from __future__ import annotations

import json
import math
from pathlib import Path

import duckdb

from app.api.schemas import SourceNetworkRequest
from app.core.config import settings
from app.services.cache import TTLCache


SOURCES = {
    'STRING': {
        'table': 'string_gene_interactions', 'left': 'gene_a', 'right': 'gene_b',
        'score': 'combined_score', 'count': 'protein_pair_count', 'filter': 'true',
        'detail': "case when has_physical_support then 'Includes physical support' else 'Functional association; not necessarily physical binding' end",
        'directions': ['both'], 'directed': False, 'metric': 'STRING combined score',
        'note': 'STRING protein associations can be functional rather than direct physical interactions. No additional score cutoff is applied.',
    },
    'IntAct': {
        'table': 'intact_protein_interactions', 'left': 'protein_a_gene', 'right': 'protein_b_gene',
        'score': 'max_score', 'count': 'evidence_count', 'filter': 'true',
        'detail': "concat_ws('; ', detection_method, interaction_type, publication_identifier)",
        'directions': ['both'], 'directed': False, 'metric': 'IntAct maximum MI score',
        'note': 'Imported protein interaction records; no regulatory direction or additional score cutoff is inferred. Annotations are representative source records.',
    },
    'ChIP-Atlas': {
        'table': 'chip_atlas_tf_target_summary', 'left': 'tf_gene', 'right': 'target_gene',
        'score': 'supporting_experiment_count', 'count': 'supporting_experiment_count',
        'filter': 'supporting_experiment_count > 0',
        'detail': "concat('Binding near TSS; ', genome_build, '; window ±', tss_window_kb, ' kb; ', context_scope)",
        'directions': ['upstream', 'downstream'], 'directed': True, 'metric': 'Supporting experiments',
        'note': 'Arrow: binding protein → gene with nearby TSS binding evidence. Not proof of activation, repression or functional regulation. Positive binding support only; no added FDR threshold.',
    },
    'KnockTF': {
        'table': 'knocktf_tf_target_summary', 'left': 'tf_gene', 'right': 'target_gene',
        'score': 'best_corrected_p', 'count': 'experiment_count',
        'filter': 'best_corrected_p <= 0.05',
        'detail': "concat('Perturbed TF → responding gene; mean log2FC=', mean_log2fc, '; up/down records=', up_count, '/', down_count)",
        'directions': ['upstream', 'downstream'], 'directed': True, 'metric': 'Best source-adjusted P (lower is stronger)',
        'note': 'Arrow: perturbed TF → responding gene, not direct binding. Retained pairs have best source-reported corrected P ≤ 0.05 across imported experiments; no new across-experiment correction is applied. Mixed responses can occur.',
    },
}
for name, tag in [('RNAInter', 'RNAInter_RP'), ('ENCORI', 'ENCORI_RP'), ('NPInter', 'NPInter')]:
    SOURCES[name] = {
        'table': 'rna_protein_interaction_edges', 'left': 'rna_symbol', 'right': 'protein_gene',
        'score': 'score', 'count': '1', 'filter': f"evidence_source = '{tag}'",
        'detail': 'evidence_summary', 'directions': ['input_rna', 'input_protein'],
        'directed': False, 'metric': 'Imported RNA–protein records',
        'note': f'{name} RNA–protein records only; other sources are not pooled. RNA/protein roles do not imply regulatory direction. Evidence can differ in strength and is not necessarily validated direct binding. No additional score cutoff; same-symbol pairs are excluded by the import.',
    }


class SourceNetworkService:
    def __init__(self, db_path: Path | None = None):
        self.db_path = db_path or settings.processed_dir / 'relationships.duckdb'
        self.cache = TTLCache(ttl_seconds=300, max_entries=32)

    def lookup(self, request: SourceNetworkRequest) -> dict:
        queries = list(dict.fromkeys(g.strip().upper() for g in request.target_items if g.strip()))
        if not 2 <= len(queries) <= 200:
            raise ValueError('Enter 2–200 distinct input symbols.')
        spec = SOURCES[request.source]
        if request.view == 'partners' and request.direction not in spec['directions']:
            raise ValueError(f"{request.source} partner views require direction: {', '.join(spec['directions'])}")
        cache_key = json.dumps(request.model_dump(), sort_keys=True) + str(self.db_path.stat().st_mtime_ns if self.db_path.exists() else 0)
        cached = self.cache.get(cache_key)
        if cached is not None:
            return cached
        nodes = [{'id': gene, 'is_input': True, 'matched_query_count': 0, 'matched_queries': [], 'degree': 0} for gene in queries]
        payload = {
            'request': request.model_dump(), 'query_genes': queries, 'source': request.source,
            'available': False, 'status': 'unavailable', 'nodes': nodes, 'edges': [], 'partners': [],
            'total_partner_count': 0, 'eligible_partner_count': 0, 'shown_partner_count': 0,
            'total_edge_count': 0, 'metric': spec['metric'], 'directed': spec['directed'],
            'interpretation': spec['note'] + ' Source-wide evidence; patient cohort, subtype, mutation, stage and expression-similarity filters do not apply. No record is not proof of no interaction.',
            'ranking': 'Distinct matched input count descending, then strongest source-specific pair evidence, then symbol. Overlap is computed before limiting external nodes. Edge widths are uniform; external node size represents matched input count.',
            'warnings': [],
        }
        if not self.db_path.exists():
            payload['warnings'] = ['Relationship database is missing.']
            return payload
        left, right = spec['left'], spec['right']
        if request.view == 'among':
            where = f'{left} in (select unnest(?)) and {right} in (select unnest(?))'
            params = [queries, queries]
        elif request.direction in ['upstream', 'input_protein']:
            where, params = f'{right} in (select unnest(?))', [queries]
        elif request.direction in ['downstream', 'input_rna']:
            where, params = f'{left} in (select unnest(?))', [queries]
        else:
            where = f'({left} in (select unnest(?)) or {right} in (select unnest(?)))'
            params = [queries, queries]
        score_aggregate = 'min' if request.source == 'KnockTF' else 'max'
        is_rp = request.source in ['RNAInter', 'ENCORI', 'NPInter']
        count_aggregate = 'sum' if is_rp else 'max'
        try:
            with duckdb.connect(str(self.db_path), read_only=True) as db:
                rows = db.execute(f'''
                    select {left}, {right}, {score_aggregate}({spec['score']}) as score,
                           {count_aggregate}({spec['count']}) as records, min({spec['detail']}) as detail
                    from {spec['table']}
                    where ({spec['filter']}) and ({where})
                      and {left} <> {right} and trim({left}) <> '' and trim({right}) <> ''
                    group by {left}, {right}
                ''', params).fetchall()
        except duckdb.Error:
            payload['warnings'] = [f'{request.source} source table could not be read.']
            return payload
        query_set = set(queries)
        edges, candidates = [], {}
        for a, b, score, records, detail in rows:
            score = float(score) if score is not None and math.isfinite(float(score)) else None
            count = int(records or 0)
            rank = count if is_rp else (-score if request.source == 'KnockTF' and score is not None else score)
            edge = {'source': a, 'target': b, 'directed': spec['directed'], 'evidence_source': request.source,
                    'score': score, 'evidence_count': count, 'detail': detail,
                    'source_role': 'RNA' if is_rp else ('TF / binding protein' if spec['directed'] else 'Protein'),
                    'target_role': 'Protein' if is_rp or not spec['directed'] else 'Target gene'}
            edges.append(edge)
            if a in query_set and b in query_set:
                continue
            external, matched = (b, a) if a in query_set else (a, b)
            item = candidates.setdefault(external, {'id': external, 'matched_queries': set(), 'rank': float('-inf')})
            item['matched_queries'].add(matched)
            item['rank'] = max(item['rank'], rank if rank is not None else float('-inf'))
        partners = sorted(candidates.values(), key=lambda n: (-len(n['matched_queries']), -n['rank'], n['id']))
        eligible = [n for n in partners if not request.shared_only or len(n['matched_queries']) >= 2]
        shown = eligible if request.include_full_results else eligible[:request.partner_limit]
        allowed = query_set | {n['id'] for n in shown}
        all_eligible = query_set | {n['id'] for n in eligible}
        edge_sort = lambda e: (e['source'], e['target'])
        retained_edges = sorted([e for e in edges if e['source'] in allowed and e['target'] in allowed], key=edge_sort)
        partner_rows = [{'id': n['id'], 'is_input': False, 'matched_query_count': len(n['matched_queries']),
                         'matched_queries': sorted(n['matched_queries'])} for n in shown]
        nodes.extend(partner_rows)
        neighbors = {node['id']: set() for node in nodes}
        for edge in retained_edges:
            neighbors[edge['source']].add(edge['target'])
            neighbors[edge['target']].add(edge['source'])
        for node in nodes:
            node['degree'] = len(neighbors[node['id']])
        payload.update(available=True, status='ok' if retained_edges else 'no_matches', nodes=nodes,
                       edges=retained_edges, partners=partner_rows, total_partner_count=len(partners),
                       eligible_partner_count=len(eligible), shown_partner_count=len(shown),
                       total_edge_count=sum(e['source'] in all_eligible and e['target'] in all_eligible for e in edges))
        if not request.include_full_results:
            self.cache.set(cache_key, payload)
        return payload


source_network_service = SourceNetworkService()
