# BreastCancerAtlas

BreastCancerAtlas is a research web application for exploring breast cancer
patient cohorts, cell-line measurements, and molecular interaction evidence.
It combines a React/Vite interface with a FastAPI analysis service and local
Parquet, DuckDB, and SQLite storage.

**Research use only.** The outputs are exploratory associations, not validated
diagnostic tests, prognostic biomarkers, or treatment recommendations.

## Repository scope and reviewer access

This repository contains the application source, analysis and import scripts,
tests, schema definitions, deployment configuration, and documentation for code
review. **It does not contain the research database or a complete runnable data
snapshot.** A fresh clone can run the source-only tests and build the frontend,
but the analysis API needs the separately provisioned data described below.

Patient/cell-line matrices, clinical records, downloaded interaction datasets,
database files, precomputed results, Docker image archives, credentials, and
local environment files are deliberately excluded from Git. The small
[data/analysis_cache_targets.json](data/analysis_cache_targets.json) file is a
gene-symbol configuration, not patient data.

Reviewers can start with the [reviewer guide](docs/reviewer-guide.md), which maps
the analysis methods to their implementations and tests. For a reproducible
review, record the Git commit, dataset snapshot/checksums, complete query
parameters, and exported results together. Rebuilding from current upstream
downloads is not guaranteed to reproduce an earlier manuscript snapshot.

## Main capabilities

| Workspace | Purpose |
| --- | --- |
| Guide | Explain data layers, intended use, and interpretation limits. |
| Browse | Explore subtype-specific expression, protein abundance, and cell-line dependency summaries. |
| Search by single target | Inspect expression, correlation, survival, stage association, molecular interactions, drug evidence, and dependency evidence for one target. |
| Search by multiple targets | Analyze 2–200 targets together: measured-feature similarity, source-backed input interactions, shared TF/RBP evidence, pathway enrichment, shared drug associations, and a per-query survival table. |

Both search modes include an evidence-based result summary and JSON/CSV export.
TP53 filters distinguish mutation status, variant type, and consequence-based
predicted functional effects. These categories are not experimental proof of
gain or loss of function.

Multiple-target survival links retain the completed query's cohort, endpoint,
modality, and filters and automatically run a single-target search in a new tab.
They are **not instant links to a saved full report**: survival can reuse its
exact-context cache, while the remaining single-target analyses still need to
finish.

## Code layout

- [app/](app/): FastAPI routes, request/response models, data loading, and analyses.
- [frontend/](frontend/): React/Vite interface and frontend tests.
- [scripts/](scripts/): data import, asset construction, caching, validation, and deployment tools.
- [tests/](tests/): unit tests, API checks, and biological regression baselines.
- [semantic/](semantic/): static dataset descriptions, subtype mappings, and JSON/YAML contracts.
- [deploy/](deploy/): Dockerfiles, Nginx configuration, and the required runtime-file inventory.
- [docs/](docs/): methods, API, architecture, and deployment documentation.
- `data/` and `artifacts/`: local research inputs and generated assets; not distributed here.

## Requirements

The current development environment uses Python 3.12 and Node.js 22.20.
Python dependencies are pinned in [requirements.txt](requirements.txt); frontend
dependencies are locked in [frontend/package-lock.json](frontend/package-lock.json).
Use `npm ci` to install the locked frontend dependency tree.

For container deployment, use Docker Engine/Desktop with Compose v2 and Linux
containers. A starting allocation is 4 CPU cores, 16 GB RAM, and at least 25 GB
of free space for the runtime data and containers; rebuilding raw sources or
running many concurrent analyses may require more. Each backend worker loads
its own matrix catalog, so do not increase workers without checking memory use.

## Data preparation — required before running analyses

Obtain an authorized, internally consistent runtime snapshot from the project
maintainers, or reconstruct the assets from the appropriate upstream sources
using the import/build scripts. This repository does not provide an unrestricted
download of the research data.

The authoritative runtime inventory is
[deploy/runtime-files.json](deploy/runtime-files.json). It specifies the required
files under `data/` and `artifacts/`, including the relationship DuckDB, cohort
Parquet tables, and provenance manifests. See
[data/README.md](data/README.md) for the source families and reconstruction limits.

The snapshot must preserve its folder layout. Set `BCDB_DATA_DIR` and
`BCDB_PROCESSED_DIR` for a native Python run, or
`BCDB_DEPLOY_DATA_DIR` and `BCDB_DEPLOY_ARTIFACTS_DIR` in the Compose
environment when the data are stored outside this checkout.

Do not combine Parquet files, relationship databases, and manifests from
different snapshots. Original upstream releases, download dates, licensing
terms, and checksums should be retained with the data. Several legacy local
exports have incomplete upstream release metadata; a local bundle date must
not be presented as an upstream database release.

## Run with Docker Compose

Clone the repository, then provision the data described above:

```bash
git clone https://github.com/godkin1211/BreastCancerAtlas.git
cd BreastCancerAtlas
cp deploy/compose.env.example .env
```

Edit the local `.env` to point to your data and artifact directories. On Linux,
set `BCDB_UID` and `BCDB_GID` to the results of `id -u` and `id -g` if needed
to read the mounted files. The environment file is ignored by Git.

```bash
docker compose up -d --build --wait --wait-timeout 600
docker compose ps
```

Open **http://localhost:8080/BreastCancerAtlas/**.
The API documentation is at
**http://localhost:8080/BreastCancerAtlas/docs**.
Startup checks reject missing or inconsistent required assets. Images alone
are not a research-data distribution.

Compose binds to localhost by default and keeps the backend inside its private
network. The application does not implement user authentication; configure
appropriate access control, TLS, and a firewall before exposing it externally.
Dependency security review is also required before public deployment.

See the [Docker deployment guide](docs/docker-deployment.md) for reverse-proxy
configuration, offline transfer, UID/GID handling, and validation. That guide's
data-bearing archive examples refer to separately prepared local bundles, not
files downloadable from this GitHub repository.

## Local development

From the repository root:

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
```

Alternatively, with `uv` installed, `bash scripts/bootstrap_backend.sh` manages
the local environment. It can rebuild `.venv`; do not store unrelated files there.

After provisioning the data, validate and start the backend:

```bash
.venv/bin/python -m scripts.check_deployment
.venv/bin/python -m uvicorn app.main:app --host 127.0.0.1 --port 8000
```

In a second terminal:

```bash
cd frontend
npm ci
npm run dev -- --host 127.0.0.1
```

Vite normally serves http://localhost:5173 and proxies `/api` to
http://127.0.0.1:8000. Override `VITE_PROXY_TARGET` for a different backend.
Use `VITE_API_BASE_URL` only when the browser should call a different API origin;
configure matching CORS origins in that case. The native backend reads shell
environment variables; it does not automatically load the root `.env.example`.

The optional [service supervisor](scripts/platform_service.sh) uses ports 8001
and 5174. Its bind hosts default to localhost; set `BCDB_BACKEND_HOST`,
`BCDB_FRONTEND_HOST`, and `BCDB_PUBLIC_HOST` explicitly for another deployment.
Do not start it on ports already occupied by another service.

## Verification

The [December 2026 Spearman validation and deployment guide](docs/spearman-validation-zh.md)
documents the pairwise ranking method, the 61,146 METABRIC comparisons and
4,635 evaluable PRISM tests, and commands to reproduce the checks.

### Source-only checks (no research dataset required)

After installing the dependencies:

```bash
.venv/bin/python scripts/run_source_tests.py
cd frontend
npm ci
node --test tests/*.test.mjs
npm run lint
npm run build
```

These tests exercise schema contracts, synthetic-data analyses, cache behavior,
interaction processing, frontend logic, and deployment configuration. Passing
them does not validate a missing research dataset or reproduce manuscript figures.

### Data-dependent checks

With a complete local snapshot, the full Python suite includes API and
biological regression tests:

```bash
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python -m scripts.run_biology_benchmarks
```

Against a running Docker deployment:

```bash
python3 scripts/smoke_deployment.py --url http://127.0.0.1:8080/BreastCancerAtlas
python3 scripts/smoke_prefix_deployment.py --origin http://127.0.0.1:8080
```

## Build scripts and survival precomputation

Import and build scripts are supplied for inspection and reuse; they are not a
single-command downloader for every dataset. Confirm their input paths and
source manifests before use. Run data rebuilds separately from a live service.

Examples, after the required source inputs have been prepared:

```bash
.venv/bin/python -m scripts.build_runtime_assets
.venv/bin/python -m scripts.build_semantic_manifest
.venv/bin/python -m scripts.build_relationship_database
```

On Linux, precompute survival for measured features with:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -m scripts.build_survival_cache --workers 4
```

The default is the unfiltered All-subtype OS context across available patient
modalities. Other endpoints/subtypes can be selected with the script arguments;
additional clinical filters are calculated and cached on demand. Survival
caches match the source/method version and exact query context. Query-set FDR
is recomputed for the evaluable queried genes, not reused as genome-wide FDR.
These caches are excluded from Git.

The optional `build_analysis_cache` script generates legacy DuckDB response
caches. Current survival requests use the separate SQLite survival cache;
Docker Compose disables the legacy analysis cache by default.

## Interpretation and limitations

- The active Explorer selects TCGA and METABRIC separately. API-level pooled
  analyses are exploratory concatenations, not batch-adjusted meta-analyses.
- Similarity describes co-variation within the selected measured cohort;
  exploratory clusters are not validated molecular classes.
- Missing interaction edges mean no matching local source record was found,
  not that an interaction is biologically impossible.
- ChIP-Atlas provides near-TSS binding evidence from its human “TFs and others”
  category. Binding does not establish activation, repression, or
  breast-cancer-specific regulation; not every source antigen is a verified TF.
- Survival uses a median split, log-rank test, and unadjusted High-vs-Low Cox
  estimate. Low-event or unstable estimates are withheld. These analyses do
  not establish independent prognostic value or treatment benefit.
- CCLE expression–AUC associations, annotated drug targets, and FDA approval
  matching are distinct evidence types. Approval matching does not establish
  efficacy for a queried gene, disease subtype, or patient.
- Patient subtype labels are transcriptomic labels; cell-line subtype mappings
  are heuristic. Neither substitutes for clinical pathology measurements.

See the [output/statistics reference](docs/platform-output-reference.md),
[API reference](docs/backend-api-reference.md),
[architecture](docs/project-architecture.md), and
[relationship database guide](docs/relationship-database.md) for details.

## Security, data rights, and citation

Never commit tokens, passwords, private keys, local environment files, clinical
records, or data-bearing deployment archives. The root `.gitignore` excludes
these classes, but exclusions do not replace a staged-file review. No GitHub
token is required to run the application.

Third-party software and datasets retain their respective licenses and access
conditions. No project-wide software license is included in this repository;
making the code visible for review does not assign a new license to its inputs.

No manuscript DOI or archival software DOI is declared here. For review,
identify the repository URL and exact commit, and cite the original resources
used in the supplied data snapshot. A Git commit pins code, not the separately
distributed datasets.
