from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
from typing import Any

import duckdb

os.environ.setdefault("BCDB_DISABLE_ANALYSIS_CACHE", "1")

from app.api.schemas import CorrelationRequest, StageRequest, SurvivalRequest
from app.core.config import settings
from app.services.analysis import analysis_service
from app.services.analysis_cache import ANALYSIS_CACHE_SCHEMA_VERSION, canonical_cache_payload, request_hash
from app.services.data_loader import data_loader


DEFAULT_STAGE_FEATURE = "overall_stage"
DEFAULT_SURVIVAL_ENDPOINT = "OS"
DEFAULT_METHOD = "pearson"


def _read_targets(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def _unique(items: list[str]) -> list[str]:
    seen: set[str] = set()
    result: list[str] = []
    for item in items:
        gene = str(item).strip().upper()
        if gene and gene not in seen:
            seen.add(gene)
            result.append(gene)
    return result


def _patient_genes(*, datasets: list[str], target_modality: str) -> set[str]:
    catalog = data_loader.get_catalog()
    common: set[str] | None = None
    for dataset_name in datasets:
        dataset = catalog.patients[dataset_name]
        matrix = dataset.proteomics if target_modality == "protein_expression" else dataset.expression
        if matrix.empty:
            return set()
        columns = set(matrix.columns.astype(str).str.upper())
        common = columns if common is None else common.intersection(columns)
    return common or set()


def _cache_jobs(seed_config: dict[str, Any], *, include_protein: bool) -> list[dict[str, Any]]:
    subtype_genes = seed_config.get("subtype_genes", {})
    patient_gene_space = _patient_genes(
        datasets=["TCGA", "METABRIC"],
        target_modality="gene_expression",
    )
    jobs: list[dict[str, Any]] = []
    all_genes = _unique(seed_config.get("global_genes", []))
    for subtype, genes in subtype_genes.items():
        for gene in _unique(genes):
            if gene not in patient_gene_space:
                continue
            jobs.append(
                {
                    "gene": gene,
                    "subtype": subtype,
                    "datasets": ["TCGA", "METABRIC"],
                    "target_modality": "gene_expression",
                }
            )
    for gene in all_genes:
        if gene not in patient_gene_space:
            continue
        jobs.append(
            {
                "gene": gene,
                "subtype": "All",
                "datasets": ["TCGA", "METABRIC"],
                "target_modality": "gene_expression",
            }
        )
    if include_protein:
        measured = _patient_genes(
            datasets=["TCGA"],
            target_modality="protein_expression",
        )
        for gene in _unique(seed_config.get("protein_priority_genes", []) + all_genes):
            if gene not in measured:
                continue
            jobs.append(
                {
                    "gene": gene,
                    "subtype": "All",
                    "datasets": ["TCGA"],
                    "target_modality": "protein_expression",
                }
            )
    deduped: list[dict[str, Any]] = []
    seen: set[tuple[str, str, str, str]] = set()
    for job in jobs:
        key = (
            job["gene"],
            job["subtype"],
            "+".join(job["datasets"]),
            job["target_modality"],
        )
        if key in seen:
            continue
        seen.add(key)
        deduped.append(job)
    return deduped


def _requests_for_job(job: dict[str, Any], *, endpoints: set[str]) -> list[tuple[str, Any]]:
    base = {
        "target_type": "gene",
        "target_items": [job["gene"]],
        "target_modality": job["target_modality"],
        "datasets": job["datasets"],
        "subtype": job["subtype"],
        "mutation_filters": {},
    }
    requests = [
        (
            "correlation",
            CorrelationRequest(
                **base,
                correlation_method=DEFAULT_METHOD,
                apply_subtype_to_ccle=True,
                include_full_results=False,
                top_n=10,
                r_threshold=0.3,
                stage_feature=DEFAULT_STAGE_FEATURE,
                include_stage_heatmap=True,
            ),
        ),
        (
            "stage",
            StageRequest(
                **base,
                stage_feature=DEFAULT_STAGE_FEATURE,
            ),
        ),
        (
            "survival",
            SurvivalRequest(
                **base,
                survival_endpoint=DEFAULT_SURVIVAL_ENDPOINT,
            ),
        ),
    ]
    return [(endpoint, request) for endpoint, request in requests if endpoint in endpoints]


def _initialize_database(connection: duckdb.DuckDBPyConnection) -> None:
    connection.execute(
        """
        create table if not exists analysis_response_cache (
            endpoint varchar not null,
            request_hash varchar not null,
            request_json varchar not null,
            response_json varchar not null,
            target_gene varchar not null,
            subtype varchar not null,
            datasets varchar not null,
            target_modality varchar not null,
            method varchar,
            built_at timestamptz not null,
            schema_version varchar not null
        )
        """
    )
    connection.execute(
        """
        create table if not exists analysis_cache_errors (
            endpoint varchar not null,
            target_gene varchar not null,
            subtype varchar not null,
            datasets varchar not null,
            target_modality varchar not null,
            error_message varchar not null,
            built_at timestamptz not null,
            schema_version varchar not null
        )
        """
    )
    connection.execute(
        """
        create table if not exists analysis_cache_metadata (
            key varchar not null,
            value varchar not null,
            built_at timestamptz not null,
            schema_version varchar not null
        )
        """
    )


def _write_response(
    connection: duckdb.DuckDBPyConnection,
    *,
    endpoint: str,
    request_payload: dict[str, Any],
    response_payload: dict[str, Any],
    job: dict[str, Any],
    built_at: str,
) -> None:
    canonical_request = canonical_cache_payload(request_payload)
    key = request_hash(endpoint, canonical_request)
    connection.execute(
        """
        delete from analysis_response_cache
        where endpoint = ?
          and request_hash = ?
          and schema_version = ?
        """,
        [endpoint, key, ANALYSIS_CACHE_SCHEMA_VERSION],
    )
    connection.execute(
        """
        insert into analysis_response_cache
        values (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """,
        [
            endpoint,
            key,
            json.dumps(canonical_request, sort_keys=True, separators=(",", ":"), default=str),
            json.dumps(response_payload, sort_keys=True, separators=(",", ":"), default=str),
            job["gene"],
            job["subtype"],
            "+".join(job["datasets"]),
            job["target_modality"],
            request_payload.get("correlation_method")
            or request_payload.get("stage_feature")
            or request_payload.get("survival_endpoint"),
            built_at,
            ANALYSIS_CACHE_SCHEMA_VERSION,
        ],
    )


def _write_error(
    connection: duckdb.DuckDBPyConnection,
    *,
    endpoint: str,
    job: dict[str, Any],
    error: Exception,
    built_at: str,
) -> None:
    connection.execute(
        """
        insert into analysis_cache_errors
        values (?, ?, ?, ?, ?, ?, ?, ?)
        """,
        [
            endpoint,
            job["gene"],
            job["subtype"],
            "+".join(job["datasets"]),
            job["target_modality"],
            str(error),
            built_at,
            ANALYSIS_CACHE_SCHEMA_VERSION,
        ],
    )


def build_analysis_cache(
    *,
    target_path: Path,
    output_path: Path,
    include_protein: bool,
    max_jobs: int | None,
    endpoints: set[str],
    progress_every: int,
) -> dict[str, int]:
    seed_config = _read_targets(target_path)
    jobs = _cache_jobs(seed_config, include_protein=include_protein)
    if max_jobs is not None:
        jobs = jobs[:max_jobs]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    built_at = datetime.now(timezone.utc).isoformat()
    counts = {"jobs": len(jobs), "responses": 0, "errors": 0}
    with duckdb.connect(str(output_path)) as connection:
        _initialize_database(connection)
        connection.execute("delete from analysis_cache_errors")
        connection.execute("delete from analysis_cache_metadata")
        total_requests = sum(len(_requests_for_job(job, endpoints=endpoints)) for job in jobs)
        completed_requests = 0
        for job_index, job in enumerate(jobs, start=1):
            for endpoint, request in _requests_for_job(job, endpoints=endpoints):
                request_payload = request.model_dump()
                try:
                    if endpoint == "correlation":
                        response = analysis_service.correlation(request)
                    elif endpoint == "stage":
                        response = analysis_service.stage(request)
                    elif endpoint == "survival":
                        response = analysis_service.survival(request)
                    else:  # pragma: no cover - defensive future endpoint guard
                        raise ValueError(f"Unsupported endpoint: {endpoint}")
                    _write_response(
                        connection,
                        endpoint=endpoint,
                        request_payload=request_payload,
                        response_payload=response,
                        job=job,
                        built_at=built_at,
                    )
                    counts["responses"] += 1
                except Exception as exc:
                    _write_error(
                        connection,
                        endpoint=endpoint,
                        job=job,
                        error=exc,
                        built_at=built_at,
                    )
                    counts["errors"] += 1
                completed_requests += 1
                if progress_every and completed_requests % progress_every == 0:
                    print(
                        json.dumps(
                            {
                                "completed_requests": completed_requests,
                                "total_requests": total_requests,
                                "job": job_index,
                                "jobs": len(jobs),
                                "responses": counts["responses"],
                                "errors": counts["errors"],
                            },
                            sort_keys=True,
                        ),
                        flush=True,
                    )
        connection.execute(
            "insert into analysis_cache_metadata values (?, ?, ?, ?)",
            ["seed_config", json.dumps(seed_config, sort_keys=True), built_at, ANALYSIS_CACHE_SCHEMA_VERSION],
        )
        connection.execute(
            "insert into analysis_cache_metadata values (?, ?, ?, ?)",
            ["counts", json.dumps(counts, sort_keys=True), built_at, ANALYSIS_CACHE_SCHEMA_VERSION],
        )
    return counts


def main() -> None:
    parser = argparse.ArgumentParser(description="Build precomputed analysis response cache.")
    parser.add_argument(
        "--targets",
        type=Path,
        default=settings.data_dir / "analysis_cache_targets.json",
        help="JSON file containing global and subtype-specific cache seed genes.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=settings.analysis_cache_path,
        help="Output DuckDB path. Defaults to artifacts/analysis_cache.duckdb.",
    )
    parser.add_argument(
        "--skip-protein",
        action="store_true",
        help="Only precompute gene-expression requests.",
    )
    parser.add_argument(
        "--max-jobs",
        type=int,
        default=None,
        help="Optional cap for quick smoke builds.",
    )
    parser.add_argument(
        "--endpoints",
        default="correlation,stage,survival",
        help="Comma-separated endpoints to precompute: correlation,stage,survival.",
    )
    parser.add_argument(
        "--progress-every",
        type=int,
        default=10,
        help="Print one JSON progress line every N endpoint responses.",
    )
    args = parser.parse_args()
    endpoints = {item.strip() for item in args.endpoints.split(",") if item.strip()}
    unknown = endpoints.difference({"correlation", "stage", "survival"})
    if unknown:
        raise SystemExit(f"Unsupported endpoints: {', '.join(sorted(unknown))}")
    counts = build_analysis_cache(
        target_path=args.targets,
        output_path=args.output,
        include_protein=not args.skip_protein,
        max_jobs=args.max_jobs,
        endpoints=endpoints,
        progress_every=args.progress_every,
    )
    print(json.dumps(counts, sort_keys=True))


if __name__ == "__main__":
    main()
