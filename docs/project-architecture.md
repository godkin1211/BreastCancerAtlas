# Project Architecture

## Current deployment model

The running platform is a VM-resident exploratory analysis service. It is not
currently a Cloud Run/GCS/Redis deployment. Large matrices are loaded once from
local Parquet artifacts into a long-lived FastAPI process because repeated
matrix correlation is the dominant workload and benefits from warm memory.

```text
raw cohort and knowledge files (data/)
  -> build scripts (scripts/)
  -> normalized Parquet + DuckDB artifacts (artifacts/)
  -> in-memory runtime catalog (app/services/data_loader.py)
  -> analysis, browse, and relationship services
  -> versioned FastAPI routes (/api/v1)
  -> React/Vite Guide, Browse, single-gene Search, and multi-gene Search workspaces
```

## Data and artifact layer

- Patient and cell-line matrices are served from `artifacts/parquet/` when the
  complete runtime artifact set is present; raw CSV loading is the fallback.
- `artifacts/analysis_cache.duckdb` stores precomputed correlation/stage response
  payloads for cacheable single-gene requests. Other requests are calculated live
  and may be retained in the process-local TTL cache.
- `artifacts/survival_results.sqlite3` stores compressed, exact-context survival
  responses and non-evaluable reasons using SQLite WAL. Source/method-versioned
  keys isolate cohort filters and endpoints; both single-target survival and
  `gene_set_survival.py` reuse these results. `scripts/build_survival_cache.py`
  warms all measured TCGA/METABRIC genes and TCGA proteins for unfiltered All/OS;
  other contexts are computed and persisted on demand. FDR is query-set-specific,
  calculated after lookup rather than cached as a genome-wide value.
- `artifacts/relationships.duckdb` contains pathway membership, STRING,
  KnockTF, RNA/protein interaction, CCLE drug association, and DepMap dependency
  lookup tables.
- The large matrices are analytical artifacts, not transactional records. A
  traditional application RDBMS is therefore not on the main query path.

## Backend boundaries

- `app/api/` owns HTTP routing, validation, examples, and response models.
- `app/services/data_loader.py` owns normalization, sample alignment, subtype
  harmonization, runtime capabilities, and the in-memory catalog.
- `app/services/analysis.py` owns correlation, scatter, survival, stage,
  signature scoring orchestration, confidence summaries, and warnings.
- `app/services/gene_set.py` owns cohort-specific set similarity, hierarchical
  grouping, input-only source-backed interaction assembly, pathway over-representation,
  shared CCLE sensitivity screening, and multi-target drug aggregation.
- `app/services/browse.py` owns subtype-level ranking and distribution views.
- `app/services/relationships.py` owns read-only relationship DuckDB lookup.
- `semantic/` contains agent-readable manifests, dictionaries, and JSON schemas.

API routes are intentionally explicit and versioned. The same response contracts
support both the React client and programmatic/agent access through OpenAPI.

## Frontend boundaries

`frontend/src/main.jsx` mounts `ExplorerApp.jsx` inside `ErrorBoundary.jsx`.

- Guide is the interpretation and onboarding layer.
- Browse is subtype-first discovery.
- Search by single target is focused target-level evidence review and export.
- Search by multiple targets runs one joint target-set analysis rather than
  opening per-gene tabs or constructing a single signature score.
- URL query state and local recent-query history support reproducibility.
- Export bundles retain API payloads, warnings, cohort filters, and available
  full-result CSV blocks.

The current Explorer keeps TCGA and METABRIC separate. Single-target and
multiple-target queries use separate navigation and URL modes. They use Spearman
profile similarity within exactly one selected patient cohort and average-linkage
hierarchical clustering from the same correlation-distance matrix. Similar measured
features are compared directly with every resolved input target and exposed through
shared-by-two-or-more and target-specific rankings. The multiple-target
view retains only source-backed interaction pairs whose endpoints are both inputs;
neighbor and full TF-network expansion is intentionally omitted. A separate
`shared_tf_evidence` block intersects directed ChIP-Atlas pairs across all requested
symbols, requiring at least two distinct queries per upstream TF or downstream
target gene. These source-wide binding tables are not cohort-filtered expression
results and are displayed beneath Similar Measured Features. The backend correlation API retains its explicit
ssGSEA-like signature mode for programmatic compatibility.

## Runtime and operations

- `scripts/bootstrap_backend.sh` creates or repairs the project-local `.venv`.
- `scripts/platform_service.sh` supervises backend and frontend processes and
  performs HTTP health checks.
- Development defaults are backend 8000 and Vite 5173.
- Managed-service defaults are backend 8001 and Vite 5174.
- Environment variables under the `BCDB_` prefix override data, artifact,
  cache, CORS, host, port, and service paths.

## Scientific boundary

The architecture must preserve provenance and warnings alongside numerical
results. Correlation and expression-AUC outputs are exploratory associations;
pooled patient analysis is not batch-adjusted; survival and stage are
experimental; interaction databases do not establish clinical actionability.

Future cloud deployment should retain these semantics and the warm analytical
query model. Moving files to object storage or adding Redis is an operational
choice, not a substitute for cohort-aware statistical validation.
