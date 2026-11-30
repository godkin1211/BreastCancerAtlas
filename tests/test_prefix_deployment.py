from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]


class PrefixDeploymentTests(unittest.TestCase):
    def test_frontend_base_and_container_location_match(self):
        dockerfile = (ROOT / 'deploy/Dockerfile.web').read_text()
        self.assertIn('VITE_BASE_PATH="/BreastCancerAtlas/"', dockerfile)
        self.assertIn('/usr/share/nginx/html/BreastCancerAtlas', dockerfile)
        self.assertIn('import.meta.env.BASE_URL.replace', (ROOT / 'frontend/src/ExplorerApp.jsx').read_text())
        self.assertIn('%BASE_URL%favicon.svg', (ROOT / 'frontend/index.html').read_text())

    def test_proxy_retains_encoding_and_trusts_only_isolated_backend(self):
        config = (ROOT / 'deploy/nginx.conf').read_text()
        self.assertIn('map $request_uri $atlas_backend_uri', config)
        self.assertIn('proxy_pass http://$backend$atlas_backend_uri;', config)
        self.assertIn('location / { return 404; }', config)
        self.assertIn('absolute_redirect off;', config)
        compose = (ROOT / 'compose.yaml').read_text()
        self.assertIn('"--root-path", "/BreastCancerAtlas"', compose)
        self.assertIn('http://127.0.0.1/BreastCancerAtlas/health', compose)
        self.assertNotIn('8000:8000', compose)
        self.assertIn('proxy_pass http://127.0.0.1:8080;', (ROOT / 'deploy/nginx-host-example.conf').read_text())


if __name__ == '__main__':
    unittest.main()
