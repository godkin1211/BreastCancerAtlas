"""Read-only prefix routing checks against the public web/proxy origin."""
import argparse
import json
import re
from urllib.error import HTTPError
from urllib.request import Request, build_opener, HTTPRedirectHandler, urlopen


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


def smoke(origin):
    origin = origin.rstrip('/')
    prefix = '/BreastCancerAtlas'
    def get(path):
        with urlopen(origin + path, timeout=60) as response:
            return response.read().decode()
    html = get(prefix + '/')
    assets = re.findall(r'(?:src|href)="([^"#]+)"', html)
    assert assets and all(path.startswith(prefix + '/') for path in assets), assets
    for path in assets:
        assert get(path), path
    assert '<div id="root"' in get(prefix + '/?tab=search-multi&target=ESR1%2CPGR')
    assert '<div id="root"' in get(prefix + '/saved/view?target=ESR1')
    assert json.loads(get(prefix + '/health'))
    schema = json.loads(get(prefix + '/openapi.json'))
    assert {'url': prefix} in schema['servers'], schema.get('servers')
    for name in ['GeneSetAnalysisRequest', 'SourceNetworkRequest']:
        assert schema['components']['schemas'][name]['properties']['target_items']['maxItems'] == 200
    assert prefix + '/openapi.json' in get(prefix + '/docs')
    assert prefix + '/openapi.json' in get(prefix + '/redoc')
    assert get(prefix + '/docs/oauth2-redirect')
    a = json.loads(get(prefix + '/api/v1/metadata/genes?q=ESR1&limit=3'))
    b = json.loads(get(prefix + '/api/v1/metadata/genes?q=%45%53%52%31&limit=3'))
    assert a == b
    for path in ['/api/v1/metadata/subtypes', '/openapi.json', '/docs', '/health', '/assets/no-file.js', prefix+'/assets/no-file.js']:
        try:
            get(path)
        except HTTPError as exc:
            assert exc.code == 404, (path, exc.code)
        else:
            raise AssertionError('Unprefixed API or missing asset was served: ' + path)
    opener = build_opener(NoRedirect())
    try:
        opener.open(origin + prefix + '?tab=search-multi&target=ESR1%2CPGR', timeout=30)
    except HTTPError as exc:
        assert exc.code == 308
        assert exc.headers['Location'] == prefix + '/?tab=search-multi&target=ESR1%2CPGR', exc.headers['Location']
    else:
        raise AssertionError('Missing canonical prefix redirect')
    print('Prefix HTML/assets/API/docs, encoded query, SPA fallback, canonical redirect and unprefixed 404 checks passed.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--origin', default='http://127.0.0.1:8080')
    smoke(parser.parse_args().origin)
