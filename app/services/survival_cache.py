"""Versioned, exact-context survival results shared by single and multiple targets."""
from __future__ import annotations

import hashlib
import json
import logging
import os
from pathlib import Path
import sqlite3
import zlib

from app.core.config import settings

SURVIVAL_METHOD_VERSION = "median-split-survival-v1"
logger = logging.getLogger(__name__)


def source_fingerprint() -> str:
    # Capture once when the in-memory catalog loads, not after its source files change.
    paths = set(settings.raw_data_paths.values()) | set((settings.processed_dir / "parquet").glob("*.parquet"))
    state = []
    for path in sorted(paths):
        if path.exists():
            stat = path.stat()
            state.append((str(path), stat.st_size, stat.st_mtime_ns))
    return hashlib.sha256(json.dumps(state).encode()).hexdigest()


def survival_key(request: dict, fingerprint: str) -> str:
    payload = dict(request)
    payload["target_items"] = [str(item).strip().upper() for item in payload["target_items"]]
    payload["datasets"] = sorted(set(payload["datasets"]))
    payload["mutation_filters"] = payload.get("mutation_filters") or {}
    payload["stage_filters"] = {key: sorted(set(values)) for key, values in (payload.get("stage_filters") or {}).items() if values}
    return hashlib.sha256(json.dumps([SURVIVAL_METHOD_VERSION, fingerprint, payload], sort_keys=True).encode()).hexdigest()


class SurvivalResultCache:
    def __init__(self, path: Path | None = None):
        self.path = path or Path(os.getenv(
            "BCDB_SURVIVAL_CACHE_PATH", str(settings.processed_dir / "survival_results.sqlite3")
        ))

    def get(self, request: dict, fingerprint: str) -> dict | None:
        if not self.path.exists():
            return None
        try:
            with sqlite3.connect(f"file:{self.path}?mode=ro", uri=True, timeout=10) as connection:
                row = connection.execute("select payload from survival_results where cache_key=?", [survival_key(request, fingerprint)]).fetchone()
            return json.loads(zlib.decompress(row[0])) if row else None
        except (sqlite3.Error, zlib.error, ValueError):
            logger.warning("Survival cache read unavailable; falling back to computation")
            return None

    def put_many(self, entries: list[tuple[dict, dict]], fingerprint: str, origin: str = "on_demand") -> bool:
        if not entries:
            return True
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            with sqlite3.connect(self.path, timeout=30) as connection:
                connection.execute("pragma journal_mode=WAL")
                connection.execute("""create table if not exists survival_results (
                    cache_key text primary key, fingerprint text not null, method_version text not null,
                    request_json text not null, payload blob not null, built_at text default current_timestamp
                )""")
                connection.executemany("""insert or replace into survival_results
                    (cache_key, fingerprint, method_version, request_json, payload) values (?, ?, ?, ?, ?)""", [
                    (survival_key(request, fingerprint), fingerprint, SURVIVAL_METHOD_VERSION,
                     json.dumps(request, sort_keys=True), zlib.compress(json.dumps(
                         {"origin": origin, **value}, allow_nan=False, separators=(",", ":")
                     ).encode())) for request, value in entries
                ])
            return True
        except (OSError, sqlite3.Error, ValueError):
            logger.warning("Survival cache write unavailable; computed results remain usable", exc_info=True)
            return False


survival_result_cache = SurvivalResultCache()
