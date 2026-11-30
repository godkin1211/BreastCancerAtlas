# Backend API Reference

## Purpose

This document explains how to use the backend API exposed by the breast cancer multi-omics platform.

It is complementary to:

- [platform-output-reference.md](platform-output-reference.md)

Use this document for:

- endpoint discovery
- request construction
- typical API workflow
- `curl` examples
- error handling expectations

Use the output reference document for:

- detailed meaning of returned fields
- interpretation of statistics
- explanation of confidence, replication, and warning fields

Research use only. This API serves exploratory analyses of retrospective breast cancer patient cohorts and breast cancer cell lines. It does not provide diagnosis, pathology reporting, treatment recommendation, or validated clinical actionability assessment, and it must not replace clinical judgment or guideline-directed biomarker testing.

## Interactive API Docs

When the FastAPI server is running locally:

- Swagger UI: `http://127.0.0.1:8000/docs`
- ReDoc: `http://127.0.0.1:8000/redoc`
- OpenAPI JSON: `http://127.0.0.1:8000/openapi.json`

These URLs use the development backend. The managed VM supervisor defaults to
backend port `8001` and frontend port `5174`; its API paths are otherwise the same.

Swagger UI is now configured with:

- route summaries
- route descriptions
- request examples
- schema descriptions for the main request and shared result objects

Important boundary:

- Swagger UI and ReDoc describe backend routes and live response schemas only
- frontend-only workflows such as shareable query URLs, browser-side recent-query history, and result-bundle download do not appear as standalone API routes
- the current result bundle export is assembled client-side from existing analysis responses rather than returned by a dedicated backend endpoint

## Base URL

Local development base URL:

```text
http://127.0.0.1:8000
```

Versioned API root:

```text
/api/v1
```

## Response Conventions

### Success

Analysis endpoints generally return:

- `request`
- `cohort_definition`
- `data_sources`
- `method`
- `result`
- `statistics`
- `warnings`

Metadata endpoints return lighter payloads appropriate to the endpoint.

### Validation and runtime errors

If a request cannot be fulfilled, the API returns:

- HTTP `400`
- JSON body with a `detail` string

Typical reasons:

- no requested target genes were found in the selected matrix
- too few samples remained after filtering
- selected endpoint or stage feature is unavailable in the retained cohort
- survival or stage groups became degenerate after filtering

### No authentication

The current local/internal platform does not use bearer-token auth or session auth.

## Recommended Workflow

For a new client, the safest sequence is:

1. `GET /api/v1/metadata/manifest`
2. `GET /api/v1/metadata/genes?q=...`
3. `GET /api/v1/metadata/mutation-features`
4. `POST /api/v1/analyze/correlation`
5. Optionally call:
   - `POST /api/v1/analyze/target-expression-overview`
   - `POST /api/v1/analyze/survival`
   - `POST /api/v1/analyze/stage`
   - `POST /api/v1/analyze/druggability`

Why this order:

- the manifest tells you what is loaded and what panels are considered trusted exploratory vs experimental
- gene search prevents bad symbols
- mutation metadata prevents unsupported filter combinations
- correlation is the main query product
- experimental panels should usually be run only after the main correlation view

## Metadata Endpoints

### `GET /`

Quick banner endpoint.

Returns:

- service name
- version
- API base
- docs links

Example:

```bash
curl --fail -L http://127.0.0.1:8000/
```

### `GET /health`

Health check plus loaded dataset summary.

Useful for:

- deployment smoke tests
- confirming which runtime data assets were actually loaded

Example:

```bash
curl --fail -L http://127.0.0.1:8000/health
```

### `GET /api/v1/metadata/manifest`

Returns the runtime manifest.

Use it to discover:

- dataset counts
- canonical subtype vocabulary
- research-use-only and non-clinical interpretation guardrails
- survival endpoints
- stage features
- mutation filter capability
- panel readiness

Example:

```bash
curl --fail -L http://127.0.0.1:8000/api/v1/metadata/manifest
```

### `GET /api/v1/metadata/datasets`

Returns:

- loaded dataset metadata
- mutation filter catalog

Example:

```bash
curl --fail -L http://127.0.0.1:8000/api/v1/metadata/datasets
```

### `GET /api/v1/metadata/subtypes`

Returns the canonical patient subtype list.

Example:

```bash
curl --fail -L http://127.0.0.1:8000/api/v1/metadata/subtypes
```

### `GET /api/v1/metadata/genes`

Gene autocomplete endpoint.

Query parameters:

- `q`
  - case-insensitive substring match
- `limit`
  - max returned rows, default `20`

Example:

```bash
curl --fail -L "http://127.0.0.1:8000/api/v1/metadata/genes?q=ERB&limit=10"
```

### `GET /api/v1/metadata/stage-features`

Returns stage features available in the current runtime.

Example:

```bash
curl --fail -L http://127.0.0.1:8000/api/v1/metadata/stage-features
```

### `GET /api/v1/metadata/survival-endpoints`

Returns survival endpoints available in the current runtime.

Example:

```bash
curl --fail -L http://127.0.0.1:8000/api/v1/metadata/survival-endpoints
```

### `GET /api/v1/metadata/mutation-features`

Returns dataset-aware mutation filter definitions and value counts.

Use this before submitting `mutation_filters`.

Example:

```bash
curl --fail -L http://127.0.0.1:8000/api/v1/metadata/mutation-features
```

### `GET /api/v1/metadata/schema/{entity}`

Returns one semantic schema file from `semantic/schema/`.

Useful for:

- AI agents
- contract validation
- schema-driven clients

Example:

```bash
curl --fail -L http://127.0.0.1:8000/api/v1/metadata/schema/correlation_response
```

## Analysis Endpoints

## Shared request concepts

### `datasets`

Patient cohorts to include.

Current allowed values:

- `TCGA`
- `METABRIC`

### `subtype`

Canonical subtype filter.

Current allowed values:

- `All`
- `LumA`
- `LumB`
- `HER2`
- `Basal-like`
- `Normal`
- `Unassigned/Unknown`

Interpretation note:

- patient subtype labels are harmonized transcriptomic cohort labels derived from source molecular subtype fields
- they are not pathology receptor-status or IHC/ISH biomarker calls
- when similar labels are applied to CCLE they represent heuristic cell-line subtype proxies, not patient diagnoses
- `Normal` should be read as `Normal-like`, not as normal tissue or absence of malignancy

### `mutation_filters`

Exact-match filter dictionary. Keys and values should come from:

- `GET /api/v1/metadata/mutation-features`

Example:

```json
{
  "tp53_status": "Mut"
}
```

Do not guess these keys. They are runtime-derived.

### `target_type`

Current allowed values:

- `gene`
- `signature`

Use:

- `gene` for a single target gene
- `signature` for two or more target genes to be scored by the ssGSEA-like path

### `target_items`

List of gene symbols.

Examples:

```json
["ERBB2"]
```

```json
["ESR1", "PGR", "FOXA1"]
```

### `correlation_method`

Current allowed values:

- `pearson`
- `spearman`

## `POST /api/v1/analyze/correlation`

This is the main endpoint behind the dashboard.

It returns:

- pooled patient gene-gene correlation
- CCLE breast cancer cell-line gene-gene correlation under the independent CCLE subtype filter
- pooled patient gene-pathway correlation
- CCLE drug sensitivity block
- per-dataset patient support
- row-level conservative cross-cohort consensus annotations on pooled patient gene/pathway rows
- block-level `consensus_summary` counts for pooled patient gene/pathway blocks
- thresholded target lists for `r >= r_threshold` and `r <= -r_threshold`, with displayed rows capped at 60 per direction and total counts preserved
- `statistics.stage_correlation_heatmap` for stage-stratified target-target correlation rendering
- target resolution and subtype summaries

The response exposes patient and CCLE gene lists separately:

- `result.thresholded_targets`: patient genes at `r >= r_threshold` or `r <= -r_threshold`
- `result.ccle_thresholded_targets`: CCLE genes at the same threshold and correlation method
- `result.ccle_gene_gene`: ranked CCLE gene-correlation block with p-values, Benjamini-Hochberg FDR, and pairwise `n`

CCLE rows are computed across the retained breast cancer cell lines selected by
`ccle_subtype`. They are in-vitro associations and must not be presented as a
replication test of TCGA or METABRIC. For protein-expression targets the CCLE
gene block is empty because no CCLE protein matrix is loaded.

For `target_type=gene`, both patient and CCLE positive threshold lists prepend a
diagonal self-correlation reference row with `r=1` and
`is_self_correlation=true`. Its p-value and FDR are `null` because no independent
hypothesis test is performed for an identity correlation. Signature queries do
not receive this reference row.

For Pearson gene-correlation queries, the displayed ranked candidates also
carry leave-one-out robustness fields (`outlier_driven`, `spearman_r`,
`max_leave_one_out_delta`, `most_influential_sample_id`, and
`pearson_without_most_influential`). The dashboard marks affected rows before
the scatterplot is opened; the `Supported` filter excludes those flagged rows.
`outlier_diagnostic_evaluated` distinguishes displayed rows that were checked
from unranked full-result rows for which this additional diagnostic was not run.

For single-gene, unfiltered requests, the service first checks
`artifacts/analysis_cache.duckdb`. If a precomputed response exists, the API can
return the cached correlation, stage heatmap, or stage distribution
payload directly; otherwise it falls back to the live calculation. Signature and
mutation-filtered requests are intentionally computed on demand because their
combinatorics grow quickly.

Survival uses the separate source-versioned SQLite cache described below; legacy
DuckDB survival rows are not read by the active survival endpoint.

### Minimal single-gene example

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/correlation \
  -d '{
    "datasets": ["TCGA", "METABRIC"],
    "subtype": "All",
    "mutation_filters": {},
    "target_type": "gene",
    "target_items": ["ERBB2"],
    "correlation_method": "pearson",
    "ccle_subtype": "All",
    "apply_subtype_to_ccle": true,
    "include_full_results": false,
    "top_n": 10,
    "r_threshold": 0.3,
    "stage_feature": "overall_stage"
  }'
```

### Precompute high-value analysis responses

The cache seed list lives at `data/analysis_cache_targets.json`. It contains
literature-informed subtype marker and driver genes used to warm the most common
single-gene views.

```bash
.venv/bin/python -m scripts.build_analysis_cache
```

For a quick smoke build:

```bash
.venv/bin/python -m scripts.build_analysis_cache --max-jobs 2
```

## `POST /api/v1/analyze/gene-set`

This is the endpoint used by `Search by multiple targets`. It analyzes two to 50
input genes or proteins together in exactly one selected patient dataset.

It returns:

- pairwise Spearman rho and correlation distance `sqrt(2 * (1 - rho))`
- average-linkage hierarchical groups, medoids, distances to medoid and group prototype
- a source-backed interaction subnetwork restricted to resolved input-target pairs
- similar measured features compared directly with every input target, returned as a shared-by-two-or-more ranking plus one ranking per input target
- `shared_tf_evidence`: shared ChIP-Atlas upstream TFs and downstream target genes, each with at least two distinct matching queries
- `survival`: one independent survival row per requested symbol, using `survival_endpoint` (default OS), exact cohort filters and query-only BH-FDR
- hypergeometric pathway over-representation with Benjamini-Hochberg FDR
- drugs with expression associated with lower CCLE AUC for at least two inputs
- DGIdb-derived or PRISM target-annotated drugs matched to at least two distinct inputs

For similar-feature search, each measured candidate receives one Spearman rho per
resolved input target. `shared_results` requires rho >= 0.30 for at least two inputs
and is ordered first by supporting-target count, then by mean rho among those
supported inputs. Each `by_target` view is ordered only by rho to the selected input,
and returns the complete per-input rho list so every match remains auditable.

Full RNA-RNA, Protein-RNA, and Protein-Protein neighbor expansion is not part of
this endpoint; only source-backed edges whose two endpoints are both inputs are
returned. Full TF-network expansion is omitted; shared TF binding is returned as two evidence tables.

`shared_tf_evidence.upstream.results` groups directed ChIP-Atlas TF → target pairs
by TF and requires at least two distinct query target genes. `downstream.results`
groups by target gene and requires at least two distinct query TFs. `query_tfs`
reports which requested symbols have outgoing binding evidence in the imported
panel. Downstream targets are not necessarily TFs. No correlation, KnockTF
perturbation, or inferred edges are mixed into these counts.

This lookup uses **all normalized requested gene symbols**, including features
without usable cohort profiles. It is source-wide, not restricted by cohort,
subtype, stage, TP53 filter, modality, or similarity-view selection. The endpoint
still requires two usable measured inputs for the overall molecular-set analysis.
ChIP-Atlas coverage follows all antigens in the pinned hg38 Target Genes index,
using TSS ±5 kb, generic-human binding evidence. The source class “TFs and others”
includes non-TF binding proteins. `available_tf_count` and `query_tfs` retain their
legacy API names but refer to antigens with positive binding evidence, not a
validated TF classification. An absent match does not classify an input as a non-TF.
Positive binding support is not a significance test or proof of functional
regulation, activation, repression, or causality.

Pairs are deduplicated before counting queries and the full pair set is
intersected before truncation. Rank: matched-query count, minimum supporting
experiments across matched pairs, sum of pair-level experiment counts (all
descending), then gene symbol. The sum is **not** a unique-experiment count.
`shared_tf_limit` defaults to 100 (range 1–500), independently for each direction.
Each block has `total_count`, `returned_count`, `limit`, `status`, and `results`;
every result includes `matched_queries` and directed `evidence` with experiment
counts, maximum binding score, and source URL. Exports contain returned rows,
not undisplayed candidates. Missing source data returns `available: false` and a
warning rather than a misleading “no shared matches” result.

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/gene-set \
  -d '{
    "datasets": ["TCGA"],
    "subtype": "LumA",
    "mutation_filters": {},
    "stage_filters": {},
    "target_items": ["ESR1", "PGR", "FOXA1"],
    "target_modality": "gene_expression",
    "ccle_subtype": "All",
    "min_shared_sensitive_genes": 2,
    "min_target_genes": 2
  }'
```

## `POST /api/v1/analyze/evidence-annotations`

The Explorer calls this batch endpoint after single- or multi-gene analysis to
annotate the genes and drugs that are actually displayed. It returns:

- dataset-specific exploratory median-split log-rank screening for each gene
- guarded Cox hazard ratios only when event counts are adequate
- request-scoped, within-dataset Benjamini-Hochberg FDR
- DGIdb-derived or PRISM annotated-target drug relevance for each gene
- exact normalized brand/ingredient verification against the local FDA
  Drugs@FDA snapshot

`fda_status=not_verified` is unknown and must not be rendered as FDA rejection
or confirmed non-approval. Prognostic labels are unadjusted exploratory signals,
not validated prognostic biomarkers.

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/evidence-annotations \
  -d '{
    "datasets": ["TCGA", "METABRIC"],
    "subtype": "All",
    "genes": ["ESR1", "ERBB2"],
    "drugs": ["tamoxifen", "palbociclib"],
    "target_modality": "gene_expression",
    "survival_endpoint": "OS"
  }'
```

### Legacy explicit signature-scoring example

The correlation endpoint still accepts `target_type=signature` for
programmatic clients. The current multi-gene Explorer page does not call this
route.

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/correlation \
  -d '{
    "datasets": ["TCGA", "METABRIC"],
    "subtype": "LumA",
    "mutation_filters": {},
    "target_type": "signature",
    "target_items": ["ESR1", "PGR", "FOXA1"],
    "correlation_method": "pearson",
    "ccle_subtype": "LumA",
    "apply_subtype_to_ccle": true,
    "include_full_results": false,
    "top_n": 10
  }'
```

### When to use `include_full_results=true`

Use it when:

- you want the full tested gene, pathway, or drug list
- you are building exports
- you want downstream programmatic filtering

Leave it `false` when:

- you only need the dashboard summary blocks
- you want smaller payloads

## `POST /api/v1/analyze/target-expression-overview`

Returns the point-level target values used by the two boxplots directly below
the dashboard cohort summary:

- selected TCGA and/or METABRIC patient samples grouped by canonical molecular subtype
- all retained CCLE breast cancer cell lines grouped by their heuristic subtype proxy

This overview deliberately does not accept or apply the search subtype, stage,
or advanced alteration filters. It always shows every available subtype for the
selected patient dataset(s), regardless of the subtype used for the main query.
Each response point retains its sample or cell-line identifier, dataset, subtype,
and target value so the frontend can overlay every observation and provide hover
labels.

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/target-expression-overview \
  -d '{
    "datasets": ["TCGA"],
    "target_type": "gene",
    "target_items": ["ERBB2"],
    "target_modality": "gene_expression"
  }'
```

For explicit programmatic signature requests, `target_type` is `signature` and
the plotted value is the same combined target score used by the correlation
analysis. The current `Search by multiple targets` page uses `/analyze/gene-set`
instead and does not request this overview. CCLE is unavailable for
protein-expression targets because the current runtime has no CCLE protein matrix.

## `POST /api/v1/analyze/correlation-scatter`

Returns the paired patient values for one target–feature association together
with robustness diagnostics. Every point includes `sample_id`, dataset, subtype,
stage context, and an `is_most_influential` flag.

Set `feature_type` to:

- `gene` (the default) for a gene-expression or protein-expression feature
- `pathway` for a row from the patient pathway-score correlation table

Both modes reuse the request's dataset, subtype, stage, mutation, target-modality,
and correlation-method settings. Pathway scatter requests read the retained
patient pathway-score matrix rather than attempting to resolve the pathway name
as a gene or protein feature.

The `diagnostics` block includes:

- Pearson `r` and Spearman `rho` calculated from the same paired samples
- the absolute Pearson–Spearman difference
- the largest leave-one-out change in Pearson `r`
- the most influential sample and Pearson `r` after removing that sample
- `outlier_driven` when the largest leave-one-out change is at least `0.20`
- `rank_disagreement` when Pearson and Spearman differ by at least `0.30`
- a `central_view` covering the marginal 0.5th–99.5th percentile ranges, with
  its own display trendline and excluded-point count

The full-cohort point and correlation values are never silently changed. The
central view is a visualization aid only, and flagged samples remain part of the
reported correlation unless the researcher explicitly performs a separate
sensitivity analysis.

### Stage heatmap statistics

The correlation response includes a heatmap-friendly object at:

```json
{
  "statistics": {
    "stage_correlation_heatmap": {
      "stage_feature": "overall_stage",
      "threshold": 0.3,
      "stages": ["Stage I", "Stage II"],
      "rows": [
        {
          "target": "GRB7",
          "direction": "positive",
          "overall_r": 0.72,
          "overall_fdr": 1.2e-10,
          "cells": [
            {
              "stage": "Stage I",
              "r": 0.61,
              "p_value": 0.001,
              "fdr": 0.02,
              "n": 42,
              "support_note": null
            }
          ]
        }
      ],
      "warnings": []
    }
  }
}
```

Candidate rows come from the patient gene-gene block in RNA mode or the TCGA protein-protein block in protein mode, using `|r| >= r_threshold` and capped at 60 targets by absolute overall correlation.

### Response highlights for pooled patient rows

When pooled patient blocks are available, each returned gene or pathway row can include:

- `replication_status`
- `replicated_in_datasets`
- `tested_in_datasets`
- `consensus_tier`
- `consensus_score`
- `consensus_support_fraction`
- `consensus_mean_abs_r`

Use these fields as follows:

- `replication_status`
  - coarse label for replicated, partial, discordant, not-replicated, or single-dataset support
- `consensus_tier`
  - conservative cross-cohort ranking tier used for pooled ordering
- `consensus_score`
  - internal ranking score used to sort pooled rows; it is not a p-value and should not be reported as one
- `consensus_support_fraction`
  - fraction of tested patient cohorts that supported the row with matched sign and `FDR <= 0.05`
- `consensus_mean_abs_r`
  - mean absolute within-dataset effect size across tested patient cohorts

Each pooled patient `ResultBlock` can also include a block-level `consensus_summary` object with counts for:

- `strong`
- `moderate`
- `weak`
- `discordant`
- `single_dataset`

## `POST /api/v1/analyze/drug-sensitivity`

Standalone CCLE drug endpoint.

Use this when:

- you only need the drug panel
- you do not need patient correlation blocks

Example:

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/drug-sensitivity \
  -d '{
    "target_type": "gene",
    "target_items": ["ERBB2"],
    "subtype": "HER2",
    "correlation_method": "spearman",
    "apply_subtype_filter": true,
    "include_full_results": false,
    "top_n": 10
  }'
```

Interpretation reminder:

- this endpoint returns expression-AUC association
- it does not perform direct target-to-drug matching
- lower AUC with higher target score indicates an in vitro association with greater apparent sensitivity, and higher AUC with higher target score indicates an in vitro association with greater apparent resistance
- these associations do not establish direct target engagement, causality, or patient-level treatment benefit

### Per-query survival results and precomputation

`gene-set.survival.results` preserves all requested inputs, including rows marked
`unavailable` with a reason. Tested rows expose sample/event counts, High/Low counts,
median threshold, log-rank p, guarded HR/CI, query-set FDR, warnings, `cache_status`
(`precomputed`, `cached`, `computed`) and the exact `SurvivalRequest` for drill-down.
Both endpoints use `AnalysisService._compute_survival`; the single-target endpoint
returns the same p/HR with KM curves. FDR is recalculated over the evaluable queried
set on each multi-target request, never copied from a genome-wide or annotation FDR.

`artifacts/survival_results.sqlite3` stores compressed full survival responses and
non-evaluable reasons. SQLite WAL supports concurrent readers and precomputation.
Keys include method version, a source fingerprint captured when the runtime catalog
loads (source file paths, sizes and modification timestamps), gene, dataset, subtype,
modality, endpoint and canonical TP53/stage filters. Reload the service after source
data changes; old-version entries cannot be used by the new catalog. Legacy DuckDB
survival payloads are no longer consumed, preventing reuse of the earlier Cox fit
that incorrectly included the string dataset label as a covariate. Correlation and
stage caches are unchanged. Cache I/O failure falls back to live computation.

Build/resume all measured genes in TCGA and METABRIC, and TCGA proteins, for
**OS / All subtype / no TP53 or stage restriction**:

```bash
env PYTHONPATH=. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  .venv/bin/python scripts/build_survival_cache.py --workers 8
```

The job skips existing exact-context entries; insufficient-data results are also
recorded, never filled with zeros. `--dataset`, `--modality`, `--subtype` and
`--endpoint` warm additional contexts; `--limit 20 --cache-path /tmp/survival-smoke.sqlite3`
is a bounded smoke test. Other subtype/endpoint/filter combinations are computed
on first request and persisted. An unfiltered OS result is never a fallback for
a different requested cohort or endpoint. The multi-target table exposes the exact
cohort/endpoint and the cache-hit/new-computation counts.

## `POST /api/v1/analyze/survival`

Experimental panel.

Use this when:

- you want median-split exploratory survival output
- you understand this is not an adjusted prognostic model

Example:

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/survival \
  -d '{
    "datasets": ["TCGA"],
    "subtype": "Basal-like",
    "mutation_filters": {},
    "target_type": "gene",
    "target_items": ["EGFR"],
    "survival_endpoint": "OS"
  }'
```

Important:

- `hazard_ratio` can be omitted by low-event guardrails
- `warnings` must be read before interpretation

## `POST /api/v1/analyze/stage`

Experimental panel.

Use this when:

- you want nonparametric target-score comparison across stage groups

Example:

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/stage \
  -d '{
    "datasets": ["TCGA", "METABRIC"],
    "subtype": "All",
    "mutation_filters": {},
    "target_type": "gene",
    "target_items": ["MKI67"],
    "stage_feature": "overall_stage"
  }'
```

Practical recommendation:

- prefer `overall_stage` first
- inspect `warnings` and dataset provenance before reading the p-value as biology

## `POST /api/v1/analyze/druggability`

DGIdb-derived interaction coverage endpoint.

Use this when:

- you want annotation support for genes or pathways
- you want to know whether approved anti-neoplastic interactions are present

Example:

```bash
curl --fail -L \
  -H "Content-Type: application/json" \
  -X POST \
  http://127.0.0.1:8000/api/v1/analyze/druggability \
  -d '{
    "genes": ["ERBB2", "ESR1", "PIK3CA"],
    "pathways": ["ERBB2 signaling", "Estrogen response late"]
  }'
```

Interpretation reminder:

- this is an annotation endpoint
- it is not a clinical recommendation engine
- a matched interaction or approved anti-neoplastic annotation does not establish breast-cancer-specific actionability, efficacy in the selected subtype, or treatment benefit

## Common Client Patterns

### Pattern 1: dashboard client

Use:

1. `manifest`
2. `genes`
3. `mutation-features`
4. `correlation`
5. optionally `survival`, `stage`, `druggability`

### Pattern 2: AI agent or notebook

Use:

1. `manifest`
2. `schema/{entity}`
3. `correlation` with `include_full_results=true`

This gives:

- contract metadata
- full result rows
- machine-readable provenance

### Pattern 3: export-oriented workflow

Use:

- `correlation` with `include_full_results=true`
- serialize `result.gene_gene.full_results`
- serialize `result.gene_pathway.full_results`
- serialize `result.gene_drug.full_results`

This is also the backend contract behind the current frontend `Download result bundle` action.

The frontend bundle currently packages:

- `bundle.json`
  - full query-state snapshot plus manifest and currently loaded analysis payloads
- `request.json`
  - request echo, cohort definition, warnings, and data sources for the main correlation call
- optional CSV blocks
  - `coexpressed_genes`
  - `correlated_pathways`
  - `ccle_drug_associations`

Because this is a frontend workflow, Swagger will still show the underlying analysis endpoints rather than a separate `bundle` route.

## Reading Returned Warnings

You should treat these as part of the formal response, not as optional UI text.

Especially important warnings include:

- pooled patient exploratory wording
- target resolution mismatch between patient and CCLE matrices
- sparse CCLE support warnings
- survival low-event guardrails
- stage sparsity or omitted-label warnings

## Reading Returned Confidence

Most analysis blocks expose:

- `level`
- `reasons`
- `sample_count`
- `top_fdr`

The confidence object is not a substitute for biological judgment, but it is a useful first-pass machine summary.

For full interpretation details, see:

- [platform-output-reference.md](platform-output-reference.md)

## Development Note

The interactive docs are generated directly from FastAPI and the live Pydantic models.

That means:

- Swagger UI reflects the running API contract
- request examples stay close to the implementation
- route descriptions drift less than standalone prose-only documentation
- if live `/openapi.json` does not show recently added schema fields such as `consensus_tier` or `consensus_summary`, the running backend process is stale and should be restarted
