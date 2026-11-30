"""Fail fast instead of silently starting with incomplete portable data."""
from pathlib import Path
import json
import os

ROOT = Path(__file__).resolve().parents[1]


def required_files(root: Path = ROOT) -> list[str]:
    return json.loads((root / 'deploy/runtime-files.json').read_text())['required']


def check() -> None:
    from app.core.config import settings
    import duckdb

    roots = {'data': settings.data_dir, 'artifacts': settings.processed_dir}
    missing = []
    for name in required_files():
        prefix, relative = name.split('/', 1)
        path = roots[prefix] / relative
        if not path.is_file() or not os.access(path, os.R_OK):
            missing.append(str(path))
    if missing:
        raise SystemExit('Missing/unreadable deployment assets:\n' + '\n'.join(missing)
                         + '\nExtract the complete deployment bundle; check UID and read permissions.')
    database = settings.processed_dir / 'relationships.duckdb'
    if Path(str(database) + '.wal').exists():
        raise SystemExit('Relationship database has a WAL. Finish/checkpoint the source database before deployment.')
    with duckdb.connect(str(database), read_only=True) as connection:
        for table in ('chip_atlas_tf_target_summary', 'knocktf_tf_target_summary',
                      'string_gene_interactions', 'intact_protein_interactions',
                      'rna_protein_interaction_edges', 'rna_protein_interactions',
                      'ccle_gene_drug_activity', 'cytosig_cytokine_response',
                      'patient_subtype_gene_presence'):
            connection.execute(f'SELECT * FROM {table} LIMIT 1').fetchall()
        expected = json.loads((settings.data_dir / 'chip_atlas/manifest.json').read_text())
        actual = connection.execute('SELECT count(*) FROM chip_atlas_tf_target_summary').fetchone()[0]
        if actual != expected['target_row_count']:
            raise SystemExit('ChIP-Atlas database and source manifest disagree; use a consistent snapshot.')
    cache = Path(os.getenv('BCDB_SURVIVAL_CACHE_PATH', str(settings.processed_dir / 'survival_results.sqlite3')))
    cache.parent.mkdir(parents=True, exist_ok=True)
    if not os.access(cache.parent, os.W_OK):
        raise SystemExit(f'Cache directory is not writable: {cache.parent}')
    print(f'Deployment assets verified; ChIP-Atlas pairs: {actual:,}', flush=True)


if __name__ == '__main__':
    check()
