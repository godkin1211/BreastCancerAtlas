"""Resume-safe all-feature survival precompute. Defaults: All subtype, unfiltered OS.

env PYTHONPATH=. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python scripts/build_survival_cache.py --workers 8
Other contexts can be warmed with --subtype and --endpoint. Custom clinical filters
are filled on demand by the API and never fall back to a broader precomputed cohort.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path
import time

from app.api.schemas import SurvivalRequest
from app.services.analysis import analysis_service
from app.services.data_loader import data_loader
from app.services.survival_cache import SurvivalResultCache, survival_key

_CONTEXT = None
_BASE = None


def compute_chunk(genes):
    results = []
    for gene in genes:
        request = SurvivalRequest(**_BASE, target_type="gene", target_items=[gene])
        try:
            value = {"response": analysis_service._compute_survival(request, _CONTEXT)}
        except ValueError as exc:
            value = {"error": str(exc)}
        results.append((request.model_dump(), value))
    return results


def main():
    global _CONTEXT, _BASE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8, choices=range(1, 17))
    parser.add_argument("--dataset", choices=["TCGA", "METABRIC", "all"], default="all")
    parser.add_argument("--modality", choices=["gene_expression", "protein_expression", "all"], default="all")
    parser.add_argument("--subtype", default="All")
    parser.add_argument("--endpoint", choices=["OS", "DFS", "DSS", "PFS"], default="OS")
    parser.add_argument("--limit", type=int, default=0, help="Smoke-test subset; zero means all measured features")
    parser.add_argument("--cache-path", type=Path)
    args = parser.parse_args()
    if args.limit < 0:
        parser.error("--limit must be nonnegative")
    catalog = data_loader.get_catalog()
    cache = SurvivalResultCache(args.cache_path)
    fingerprint = data_loader.survival_source_fingerprint
    for dataset in ["TCGA", "METABRIC"] if args.dataset == "all" else [args.dataset]:
        for modality in ["gene_expression", "protein_expression"] if args.modality == "all" else [args.modality]:
            if modality == "protein_expression" and catalog.patients[dataset].proteomics.empty:
                continue
            _BASE = dict(datasets=[dataset], subtype=args.subtype, mutation_filters={}, stage_filters={},
                         target_modality=modality, survival_endpoint=args.endpoint)
            SurvivalRequest(**_BASE, target_items=["VALIDATE"])
            _CONTEXT = analysis_service._build_patient_context(**{k: v for k, v in _BASE.items() if k != "survival_endpoint"})
            genes = list(_CONTEXT["expression"].columns)
            if args.limit:
                genes = genes[:args.limit]
            # Open the cache once to identify already-computed jobs without per-gene I/O.
            import sqlite3
            existing = set()
            if cache.path.exists():
                with sqlite3.connect(f"file:{cache.path}?mode=ro", uri=True) as connection:
                    existing = {row[0] for row in connection.execute("select cache_key from survival_results where fingerprint=?", [fingerprint])}
            pending = [gene for gene in genes if survival_key(SurvivalRequest(**_BASE, target_items=[gene]).model_dump(), fingerprint) not in existing]
            started = time.monotonic()
            completed = len(genes) - len(pending)
            failed = 0
            print(json.dumps({"dataset": dataset, "modality": modality, "total": len(genes), "already_cached": completed, "pending": len(pending)}), flush=True)
            chunks = [pending[i:i + 50] for i in range(0, len(pending), 50)]
            # Fork after loading immutable context so workers share the matrices copy-on-write.
            with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("fork")) as pool:
                for entries in pool.map(compute_chunk, chunks):
                    if not cache.put_many(entries, fingerprint, "precomputed"):
                        raise RuntimeError("Precompute stopped: could not persist survival results")
                    completed += len(entries)
                    failed += sum("error" in value for _, value in entries)
                    if completed % 500 == 0 or completed == len(genes):
                        print(json.dumps({"dataset": dataset, "modality": modality, "completed": completed, "total": len(genes),
                                          "unavailable_new": failed, "elapsed_seconds": round(time.monotonic() - started, 1)}), flush=True)
    print("Survival precompute complete (unavailable features are recorded with reasons).", flush=True)


if __name__ == "__main__":
    main()
