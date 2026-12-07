from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any

import duckdb

from app.core.config import settings


ANALYSIS_CACHE_SCHEMA_VERSION = "analysis-cache-v4"
CACHEABLE_ENDPOINTS = {"correlation", "stage", "survival"}
DATASET_ORDER = {"TCGA": 0, "METABRIC": 1}


def canonical_cache_payload(payload: dict[str, Any]) -> dict[str, Any]:
    canonical = copy.deepcopy(payload)
    if "datasets" in canonical:
        canonical["datasets"] = sorted(
            [str(item).upper() for item in canonical.get("datasets") or []],
            key=lambda item: DATASET_ORDER.get(item, 99),
        )
    if "target_items" in canonical:
        canonical["target_items"] = [
            str(item).strip().upper()
            for item in canonical.get("target_items") or []
            if str(item).strip()
        ]
    if "mutation_filters" not in canonical or canonical["mutation_filters"] is None:
        canonical["mutation_filters"] = {}
    if not canonical.get("stage_filters"):
        canonical.pop("stage_filters", None)
    return canonical


def request_hash(endpoint: str, payload: dict[str, Any]) -> str:
    canonical = {
        "endpoint": endpoint,
        "schema_version": ANALYSIS_CACHE_SCHEMA_VERSION,
        "payload": canonical_cache_payload(payload),
    }
    serialized = json.dumps(canonical, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha1(serialized.encode("utf-8")).hexdigest()


def is_cacheable_request(endpoint: str, payload: dict[str, Any]) -> bool:
    if endpoint not in CACHEABLE_ENDPOINTS:
        return False
    target_items = [item for item in payload.get("target_items", []) if str(item).strip()]
    if payload.get("target_type") != "gene" or len(target_items) != 1:
        return False
    if payload.get("mutation_filters"):
        return False
    if payload.get("stage_filters"):
        return False
    if endpoint == "correlation" and payload.get("include_full_results"):
        return False
    return True


class AnalysisResponseCache:
    def __init__(self, db_path: Path | None = None) -> None:
        self.db_path = db_path or settings.analysis_cache_path

    def get(self, endpoint: str, payload: dict[str, Any]) -> dict[str, Any] | None:
        if not settings.analysis_cache_enabled:
            return None
        if not is_cacheable_request(endpoint, payload):
            return None
        if not self.db_path.exists():
            return None
        key = request_hash(endpoint, payload)
        try:
            with duckdb.connect(str(self.db_path), read_only=True) as connection:
                row = connection.execute(
                    """
                    select response_json
                    from analysis_response_cache
                    where endpoint = ?
                      and request_hash = ?
                      and schema_version = ?
                    limit 1
                    """,
                    [endpoint, key, ANALYSIS_CACHE_SCHEMA_VERSION],
                ).fetchone()
        except duckdb.Error:
            return None
        if row is None:
            return None
        return json.loads(row[0])


analysis_response_cache = AnalysisResponseCache()
