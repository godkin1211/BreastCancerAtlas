"""Read-only HTTP analysis checks through the deployed frontend proxy."""
import argparse
import json
from urllib.error import HTTPError
from urllib.request import Request, urlopen


def smoke(base: str) -> None:
    def call(path, body=None):
        payload = None if body is None else json.dumps(body).encode()
        request = Request(base.rstrip('/') + path, data=payload,
                          headers={'Content-Type': 'application/json'})
        with urlopen(request, timeout=600) as response:
            value = json.load(response)
        print(f'OK {path}', flush=True)
        return value

    with urlopen(base.rstrip('/') + '/', timeout=30) as response:
        if b'<div id="root"' not in response.read():
            raise AssertionError('Frontend HTML missing React root')
    call('/health')
    manifest = call('/api/v1/metadata/manifest')
    schemas = call('/openapi.json')['components']['schemas']
    for model, field in [('GeneSetAnalysisRequest', 'target_items'), ('SourceNetworkRequest', 'target_items'), ('EvidenceAnnotationRequest', 'genes')]:
        if schemas[model]['properties'][field]['maxItems'] != 200:
            raise AssertionError(f'{model} does not support 200 inputs')
    for path, field in [('/api/v1/analyze/gene-set','target_items'), ('/api/v1/analyze/source-network','target_items'), ('/api/v1/analyze/evidence-annotations','genes')]:
        try:
            call(path, {field: [f'TEST{i}' for i in range(201)]})
        except HTTPError as exc:
            if exc.code != 422:
                raise
        else:
            raise AssertionError(f'{path} accepted 201 inputs')
    # Response wrappers may evolve; inspect the serialized manifest for its source name.
    if 'ChIP-Atlas Target Genes' not in json.dumps(manifest):
        raise AssertionError('ChIP-Atlas metadata missing')
    relationship = call('/api/v1/relationships/gene/ESR1?dataset=TCGA&subtype=All&limit=3&evidence_only=true')
    if not relationship['result']['chip_atlas_targets']:
        raise AssertionError('ChIP-Atlas relationship lookup empty')
    common = {'datasets': ['METABRIC'], 'subtype': 'All', 'target_items': ['AR']}
    correlation = call('/api/v1/analyze/correlation', {**common, 'ccle_subtype': 'All',
                       'top_n': 3, 'include_stage_heatmap': False})
    if not correlation['result']['gene_gene']['top_positive']:
        raise AssertionError('Patient correlation results empty')
    survival = call('/api/v1/analyze/survival', {**common, 'survival_endpoint': 'OS'})
    if not survival['result']['curves']:
        raise AssertionError('Survival curves empty')
    group = call('/api/v1/analyze/gene-set', {**common, 'target_items': ['AR', 'FOXA1', 'GATA3'],
                 'shared_tf_limit': 3, 'similar_limit': 3, 'pathway_limit': 5, 'drug_limit': 5})
    if not group['shared_tf_evidence']['available'] or group['shared_tf_evidence']['available_tf_count'] <= 25:
        raise AssertionError('Expanded ChIP-Atlas coverage unavailable')
    for source, direction in [('STRING', 'both'), ('ChIP-Atlas', 'upstream'), ('RNAInter', 'input_rna')]:
        network = call('/api/v1/analyze/source-network', {
            'target_items': ['ESR1', 'PGR', 'FOXA1'], 'source': source,
            'view': 'partners', 'direction': direction, 'shared_only': True, 'partner_limit': 10,
        })
        if not network['available'] or not network['partners'] or network['shown_partner_count'] > 10:
            raise AssertionError(f'{source} source-network check failed')
        if any(edge['evidence_source'] != source for edge in network['edges']):
            raise AssertionError('Source-network evidence was mixed across sources')
    print('Deployment smoke checks passed.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--url', default='http://127.0.0.1:8080/BreastCancerAtlas')
    smoke(parser.parse_args().url)
