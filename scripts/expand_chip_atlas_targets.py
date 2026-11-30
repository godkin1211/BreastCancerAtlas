"""Import every hg38 Target Genes antigen with resumable, verified checkpoints.

The source class is 'TFs and others', not a sequence-specific TF catalogue.
An incomplete download never replaces the active source summary.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime
from zoneinfo import ZoneInfo
import gzip
import hashlib
import json
from pathlib import Path
import shutil
from urllib.parse import quote
from urllib.error import HTTPError

from scripts.import_chip_atlas_targets import (
    CHIP_ATLAS_INDEX_URL, CHIP_ATLAS_DATA_BASE_URL, CHIP_ATLAS_SOURCE_URL,
    CHIP_ATLAS_LICENSE, OUTPUT_COLUMNS, _request, _format_value, parse_target_tsv,
)
from app.core.config import settings


def checksum(path: Path) -> str:
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def import_all(output_dir: Path, *, workers: int = 4, snapshot: str | None = None,
               allow_unavailable: bool = False) -> dict:
    snapshot = snapshot or datetime.now(ZoneInfo('Asia/Taipei')).date().isoformat()
    checkpoint = output_dir / 'checkpoints' / snapshot
    checkpoint.mkdir(parents=True, exist_ok=True)
    index_path = checkpoint / 'target_genes_analysis.json'
    if not index_path.exists():
        with _request(CHIP_ATLAS_INDEX_URL, timeout=120) as response:
            raw = response.read()
        json.loads(raw)  # Validate before saving the pinned index.
        index_path.write_bytes(raw)
    payload = json.loads(index_path.read_bytes())
    antigens = sorted(set(payload['hg38']))
    if not antigens or any(not isinstance(name, str) or not name.strip() for name in antigens):
        raise ValueError('Invalid hg38 source antigen index')
    normalized = [name.strip().upper() for name in antigens]
    if len(set(normalized)) != len(antigens):
        raise ValueError('Source antigens collide after uppercase normalization')

    def download(antigen: str) -> dict:
        key = hashlib.sha256(antigen.encode()).hexdigest()[:24]
        chunk = checkpoint / f'{key}.tsv.gz'
        record_path = checkpoint / f'{key}.json'
        url = f'{CHIP_ATLAS_DATA_BASE_URL}/hg38/target/{quote(antigen, safe="")}.5.tsv'
        if chunk.exists() and record_path.exists():
            record = json.loads(record_path.read_text())
            if record.get('source_url') == url and record.get('chunk_sha256') == checksum(chunk):
                return record
        with _request(url, timeout=120) as response:
            parsed = parse_target_tsv(response, antigen=antigen, genome_build='hg38',
                                      tss_window_kb=5, source_url=url, download_date=snapshot)
        temporary = chunk.with_suffix('.tmp')
        with gzip.open(temporary, 'wt', encoding='utf-8', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS, delimiter='\t')
            for row in parsed.rows:
                writer.writerow({column: _format_value(row[column]) for column in OUTPUT_COLUMNS})
        temporary.replace(chunk)
        record = dict(antigen=antigen, source_url=url, source_sha256=parsed.source_sha256,
                      source_byte_count=parsed.source_byte_count, target_row_count=len(parsed.rows),
                      total_experiment_count=parsed.total_experiment_count,
                      chunk_file=chunk.name, chunk_sha256=checksum(chunk))
        record_path.write_text(json.dumps(record, indent=2) + '\n')
        return record

    records, failures, unavailable = [], [], []
    print(f'Pinned hg38 index: {len(antigens)} antigens; snapshot {snapshot}', flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(download, antigen): antigen for antigen in antigens}
        for done, future in enumerate(as_completed(jobs), 1):
            antigen = jobs[future]
            try:
                records.append(future.result())
            except Exception as exc:
                cause = exc if isinstance(exc, HTTPError) else exc.__cause__
                record = {'antigen': antigen, 'error': str(exc)}
                if allow_unavailable and isinstance(cause, HTTPError) and cause.code == 404:
                    record.update(http_status=404, source_url=cause.url)
                    unavailable.append(record)
                    print(f'UNAVAILABLE {antigen}: upstream HTTP 404', flush=True)
                else:
                    failures.append(record)
                    print(f'FAILED {antigen}: {exc}', flush=True)
            if done % 25 == 0 or done == len(jobs):
                print(f'{done}/{len(jobs)} processed; {len(failures)} failures', flush=True)
    (checkpoint / 'failures.json').write_text(json.dumps(failures, indent=2) + '\n')
    if failures:
        raise RuntimeError(f'{len(failures)} downloads failed; rerun with --snapshot {snapshot}. Active source unchanged.')

    records.sort(key=lambda row: row['antigen'])
    staged = output_dir / 'tf_target_summary.expanded.tsv.gz'
    # Concatenated gzip members: one header, followed by headerless antigen chunks.
    with gzip.open(staged, 'wt', encoding='utf-8', newline='') as handle:
        csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS, delimiter='\t').writeheader()
    with staged.open('ab') as destination:
        for record in records:
            with (checkpoint / record['chunk_file']).open('rb') as source:
                shutil.copyfileobj(source, destination)
    manifest = dict(source_name='ChIP-Atlas Target Genes', source_url=CHIP_ATLAS_SOURCE_URL,
        source_index_url=CHIP_ATLAS_INDEX_URL, source_index_sha256=checksum(index_path),
        source_index_file=str(index_path.relative_to(output_dir)), license=CHIP_ATLAS_LICENSE,
        download_date=snapshot, genome_build='hg38', tss_window_kb=5,
        selection_mode='all_available_target_genes_antigens', source_antigen_class='TFs and others',
        selection_rule='Every antigen in the pinned hg38 Target Genes index; no breast-cancer panel restriction.',
        source_antigen_count=len(antigens), antigen_count=len(records),
        unavailable_antigens=sorted(unavailable, key=lambda row: row['antigen']),
        unavailable_antigen_count=len(unavailable),
        antigens_with_binding_count=sum(row['target_row_count'] > 0 for row in records),
        target_row_count=sum(row['target_row_count'] for row in records),
        processing_summary='All source-indexed hg38 Target Genes antigens (TFs and others). Positive SRX/ERX/DRX binding scores within TSS +/-5 kb retained; STRING column excluded.',
        output_file='tf_target_summary.tsv.gz', output_sha256=checksum(staged), antigens=records)
    (output_dir / 'manifest.expanded.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(f'Staged {len(records)} antigens, {manifest["target_row_count"]:,} pairs in {staged}', flush=True)
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=settings.data_dir / 'chip_atlas')
    parser.add_argument('--workers', type=int, default=4, choices=range(1, 9))
    parser.add_argument('--snapshot', help='Pinned snapshot date; use the same date to resume')
    parser.add_argument('--allow-unavailable', action='store_true',
                        help='Record upstream HTTP 404 files as unavailable; all other failures still block publication')
    args = parser.parse_args()
    import_all(args.output_dir, workers=args.workers, snapshot=args.snapshot,
               allow_unavailable=args.allow_unavailable)
