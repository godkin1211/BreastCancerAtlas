"""Create a portable runtime + data archive without backups, secrets or live caches.

Only Python's standard library is required. Never run during a data rebuild.
The archive is a runtime deployment snapshot, not a raw-data reprocessing bundle.
"""
import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile

ROOT = Path(__file__).resolve().parents[1]


def collect_files(root: Path) -> list[Path]:
    spec = json.loads((root / 'deploy/runtime-files.json').read_text())
    names = set(spec['required'])
    names.update(name for name in spec['optional'] if (root / name).is_file())
    names.update(['compose.yaml', '.dockerignore', 'requirements.txt', 'README.md',
                  'docs/docker-deployment.md', 'scripts/check_deployment.py',
                  'scripts/package_deployment.py', 'scripts/smoke_deployment.py', 'scripts/smoke_prefix_deployment.py',
                  'frontend/index.html', 'frontend/package.json',
                  'frontend/package-lock.json', 'frontend/vite.config.js'])
    for folder in ('app', 'semantic', 'deploy', 'frontend/src', 'frontend/public'):
        for path in (root / folder).rglob('*'):
            if path.is_file() and '__pycache__' not in path.parts and path.suffix != '.pyc' and not path.name.startswith('.env'):
                names.add(path.relative_to(root).as_posix())
    files = [root / name for name in sorted(names)]
    for path in files:
        if not path.is_file() or path.is_symlink() or not path.resolve().is_relative_to(root.resolve()):
            raise ValueError(f'Missing or unsafe package input: {path}')
    if (root / 'artifacts/relationships.duckdb.wal').exists():
        raise ValueError('Relationship DB has a WAL; checkpoint it before packaging.')
    return files


class HashReader:
    def __init__(self, handle):
        self.handle = handle
        self.digest = hashlib.sha256()

    def read(self, size=-1):
        value = self.handle.read(size)
        self.digest.update(value)
        return value


def package(root: Path, output: Path, images: Path | None = None) -> None:
    files = collect_files(root)
    items = [(path, path.relative_to(root).as_posix()) for path in files]
    if images:
        if not images.is_file() or images.is_symlink():
            raise ValueError('Image archive must be a regular docker save file')
        items.append((images, 'docker-images.tar'))
    total = sum(path.stat().st_size for path, _ in items)
    print(f'Packaging {len(items)} files, {total / 1024**3:.2f} GiB before compression', flush=True)
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        raise FileExistsError(output)
    partial = output.with_name(output.name + '.partial')
    records = []
    observed = []
    # Reserve the name atomically; never overwrite an existing bundle or partial run.
    with partial.open('xb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', compresslevel=1) as compressed:
        with tarfile.open(fileobj=compressed, mode='w|') as archive:
            for path, name in items:
                before = path.stat()
                info = archive.gettarinfo(str(path), arcname='breast-cancer-atlas/' + name)
                info.uid = info.gid = 0
                info.uname = info.gname = ''
                info.mode = 0o755 if name.endswith('.sh') else 0o644
                with path.open('rb') as handle:
                    reader = HashReader(handle)
                    archive.addfile(info, reader)
                after = path.stat()
                if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
                    raise RuntimeError(f'Input changed during packaging: {name}; discard partial archive and retry')
                records.append({'path': name, 'size': info.size, 'sha256': reader.digest.hexdigest()})
                observed.append((path, after))
                if info.size > 100 * 1024**2:
                    print(f'Archived {name}', flush=True)
            for path, previous in observed:
                current = path.stat()
                if (current.st_size, current.st_mtime_ns, current.st_ino) != (previous.st_size, previous.st_mtime_ns, previous.st_ino):
                    raise RuntimeError(f'Input changed before archive completion: {path}')
            if (root / 'artifacts/relationships.duckdb.wal').exists():
                raise RuntimeError('Database writes began during packaging; discard partial archive')
            manifest = {'created_at': datetime.now(timezone.utc).isoformat(),
                        'kind': 'runtime-deployment', 'images_included': images is not None, 'files': records}
            extras = {
                'DEPLOYMENT-MANIFEST.json': json.dumps(manifest, indent=2) + '\n',
                'SHA256SUMS': ''.join(f'{r["sha256"]}  {r["path"]}\n' for r in records),
            }
            for name, text in extras.items():
                payload = text.encode()
                info = tarfile.TarInfo('breast-cancer-atlas/' + name)
                info.size, info.mode = len(payload), 0o644
                archive.addfile(info, io.BytesIO(payload))
    partial.rename(output)
    print(f'Ready: {output} ({output.stat().st_size / 1024**3:.2f} GiB)', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--images', type=Path, help='Optional archive created with docker save for offline deployment')
    parser.add_argument('--list', action='store_true', help='List runtime inputs without creating an archive')
    args = parser.parse_args()
    if args.list:
        for path in collect_files(ROOT):
            print(path.relative_to(ROOT))
    else:
        package(ROOT, args.output.resolve(), args.images.resolve() if args.images else None)
