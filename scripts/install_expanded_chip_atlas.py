"""Validate and install the staged full-source ChIP-Atlas snapshot.

Run with the API stopped. A separate database copy is built and checked first;
the previous database and source assets are preserved for rollback.
"""
from __future__ import annotations

import json
from pathlib import Path
import shutil
import duckdb

from app.core.config import settings
from scripts.expand_chip_atlas_targets import checksum
from scripts.build_relationship_database import _build_chip_atlas_tables, _write_metadata


def install() -> None:
    root = settings.data_dir / 'chip_atlas'
    manifest_path = root / 'manifest.expanded.json'
    summary = root / 'tf_target_summary.expanded.tsv.gz'
    manifest = json.loads(manifest_path.read_text())
    assert manifest['selection_mode'] == 'all_available_target_genes_antigens'
    assert checksum(summary) == manifest['output_sha256']
    source_index = root / manifest['source_index_file']
    assert checksum(source_index) == manifest['source_index_sha256']
    index = json.loads(source_index.read_text())
    imported = {row['antigen'] for row in manifest['antigens']}
    unavailable = {row['antigen'] for row in manifest.get('unavailable_antigens', [])}
    assert not (imported & unavailable)
    assert all(row['http_status'] == 404 for row in manifest.get('unavailable_antigens', []))
    assert set(index['hg38']) == imported | unavailable
    active = settings.processed_dir / 'relationships.duckdb'
    staged = settings.processed_dir / 'relationships.chipatlas-expanded.duckdb'
    backup = settings.processed_dir / f'relationships.before-chipatlas-{manifest["download_date"]}.duckdb'
    if backup.exists():
        raise RuntimeError(f'Backup already exists: {backup}; inspect before reinstalling')
    print('Copying relationship database for isolated ChIP-Atlas update', flush=True)
    shutil.copy2(active, staged)
    with duckdb.connect(str(staged)) as connection:
        connection.execute('set threads=4')
        tables = [row[0] for row in connection.execute(
            "select table_name from information_schema.tables where table_type='BASE TABLE' "
            "and table_name not in ('chip_atlas_tf_target_summary','relationship_metadata')"
        ).fetchall()]
        before = {table: connection.execute(f'select count(*) from "{table}"').fetchone()[0] for table in tables}
        connection.execute('begin transaction')
        connection.execute('drop index if exists chip_atlas_tf_idx')
        connection.execute('drop index if exists chip_atlas_target_idx')
        _build_chip_atlas_tables(connection, settings.data_dir, summary_path=summary, manifest_path=manifest_path)
        count, antigens = connection.execute('select count(*), count(distinct tf_gene) from chip_atlas_tf_target_summary').fetchone()
        assert count == manifest['target_row_count'], (count, manifest['target_row_count'])
        assert antigens == manifest['antigens_with_binding_count']
        assert connection.execute('select count(*) from chip_atlas_tf_target_summary where supporting_experiment_count <= 0').fetchone()[0] == 0
        duplicates = connection.execute('select count(*) from (select tf_gene, target_gene from chip_atlas_tf_target_summary group by 1,2 having count(*) > 1)').fetchone()[0]
        assert duplicates == 0, f'{duplicates} duplicated antigen-target pairs'
        for view in ('chip_atlas_regulators', 'chip_atlas_targets', 'chip_atlas_regulators_by_subtype', 'chip_atlas_targets_by_subtype'):
            connection.execute(f'select * from {view} limit 1').fetchall()
        after = {table: connection.execute(f'select count(*) from "{table}"').fetchone()[0] for table in tables}
        assert before == after, 'Unrelated relationship tables changed'
        _write_metadata(connection, active)
        connection.execute('commit')
        connection.execute('checkpoint')
    archive = root / 'archive' / f'before-{manifest["download_date"]}'
    archive.mkdir(parents=True, exist_ok=True)
    for name in ('manifest.json', 'tf_target_summary.tsv.gz', 'target_genes_analysis.json'):
        path = root / name
        if path.exists():
            shutil.copy2(path, archive / name)
    active.rename(backup)
    staged.rename(active)
    summary.replace(root / 'tf_target_summary.tsv.gz')
    manifest_path.replace(root / 'manifest.json')
    shutil.copy2(source_index, root / 'target_genes_analysis.json')
    print(f'Installed {antigens:,} binding antigens and {count:,} pairs. Backup: {backup}', flush=True)
    from app.services.data_loader import data_loader
    runtime = data_loader.load(force_reload=True).dataset_manifest
    for path in (settings.processed_dir / 'dataset_manifest.runtime.json', settings.semantic_dir / 'dataset_manifest.runtime.json'):
        path.write_text(json.dumps(runtime, indent=2) + '\n')
    print('Runtime provenance manifests refreshed', flush=True)
    report = dict(snapshot=manifest['download_date'], imported_antigens=manifest['antigen_count'],
                  binding_antigens=antigens, binding_pairs=count,
                  unavailable_antigens=manifest.get('unavailable_antigens', []),
                  duplicate_pairs=duplicates, unrelated_table_counts=after,
                  previous_database=str(backup), output_sha256=manifest['output_sha256'])
    (settings.processed_dir / 'chip_atlas_expansion_validation.json').write_text(
        json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    install()
