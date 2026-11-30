# Breast Cancer Atlas frontend

The active frontend is a React/Vite evidence explorer implemented in
`src/ExplorerApp.jsx` and mounted by `src/main.jsx`.

## Workspaces

- `Guide` explains the data layers, intended research workflow, and interpretation guardrails.
- `Browse` starts from subtype context and ranks patient expression, TCGA protein abundance, and DepMap dependency extremes.
- `Search by single target` produces phenotype, correlation, interaction, drug annotation, CCLE AUC, and dependency evidence.
- `Search by multiple targets` returns one joint analysis with direct per-input similarity, input-only interactions, pathway enrichment, and shared drug evidence. Under Similar Measured Features, shared ChIP-Atlas upstream TFs and downstream target genes each require at least two distinct queries. Tables show total matches plus up to 100 ranked rows, directed evidence details, and CSV/JSON exports; this source-wide binding evidence is separate from cohort-specific similarity.

TCGA and METABRIC are selected separately in the active Explorer because their expression matrices are not jointly
normalized. The backend's signature and exploratory pooled modes are intentionally
not implied by this UI; see the [reviewer guide](../docs/reviewer-guide.md).

## Development

Both search modes begin with `ResultSummary.jsx`, using the deterministic rules in
`resultSummary.js`. The summary shows up to three findings, additional evidence on
expansion, and distinct criteria-not-met, unavailable, and failed states. It uses
the completed response's cohort and filters; current single-target display filters
also restrict association highlights. No extra API or model call is needed.

Multiple-target summaries also show two always-visible shared TF cards, separately
from the three prioritized findings. They retain source-wide ChIP-Atlas totals,
the first-ranked directed binding example, matching queries, TF-panel coverage,
and per-direction evidence links. Missing data, no common matches, and insufficient
query TFs are distinct. Rule version 1.2 exports these as `sharedTFFindings` and
does not describe binding as proven regulation or statistical significance.

Multiple-target results include a per-query survival table with sample/event counts,
guarded High-vs-Low HR and CI, log-rank p, and query-only BH-FDR. Query links open a
single-target tab and run it automatically (`run=1`), using the completed row's
dataset, subtype, TP53/stage filters, molecular basis and endpoint. A new query-panel
endpoint selector controls this table. JSON/CSV exports include its rows and links.
The multiple-target summary's prognosis finding uses this table, not the separate
input-plus-similar-feature annotation FDR family.

Findings retain numeric evidence, source, and original result rows. Evidence links
reveal the corresponding panels and move keyboard focus there. JSON exports include
`result_summary` with its rule version and provenance. Prognostic annotations use
their own phenotype context; failed refreshes cannot supply stale summary claims.

Start the backend on port 8000, then run:

```bash
npm ci
npm run dev
```

Vite proxies `/api` to `http://127.0.0.1:8000` by default. Override the proxy
with `VITE_PROXY_TARGET`, or set `VITE_API_BASE_URL` when the browser should call
another API origin directly.

## Verification

```bash
npm run lint
npm run build
npm run test:summary
```

`src/ErrorBoundary.jsx` keeps a visualization render failure from turning the
whole research workspace into a blank page. The URL retains the query state so a
researcher can reload or include the reproducible query when reporting an error.
