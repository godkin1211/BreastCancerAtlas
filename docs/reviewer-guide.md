# Reviewer guide

This guide identifies where to inspect the analysis implementation and how to
verify the code without access to research data. It does not claim that the
repository alone reproduces every manuscript result.

## 1. Establish the code and data versions

Record `git rev-parse HEAD`, the Python/Node versions, and installed dependency
versions. The source tree contains pinned direct Python requirements and an npm
lockfile; the complete resolved Python environment is not frozen here.

For data-dependent review, obtain the authorized runtime snapshot separately,
check its manifest and checksums, and record the dataset versions and query
settings. The required file layout is in
[runtime-files.json](../deploy/runtime-files.json). Do not substitute current
upstream downloads and assume they are equivalent to a historical snapshot.

No manuscript DOI, archived software DOI, or independently verified universal
reproduction claim has been added to this repository.

## 2. Inspect the methods

| Question | Implementation | Verification / interpretation |
| --- | --- | --- |
| How are samples, genes, subtypes, and TP53 filters aligned? | [data_loader.py](../app/services/data_loader.py), [schemas.py](../app/api/schemas.py) | Runtime manifests, input validation, and explicit source-derived availability. |
| How are single-target correlations, survival, and stage comparisons calculated? | [analysis.py](../app/services/analysis.py) | [Output reference](platform-output-reference.md), [survival tests](../tests/test_survival_results.py), and data-dependent API/regression tests. |
| How are similar measured features found? | [gene_set.py](../app/services/gene_set.py) | Within-cohort Spearman profiles, direct per-query similarity rankings, and exploratory correlation-distance clustering. |
| How is pathway enrichment calculated? | [gene_set.py](../app/services/gene_set.py) | One-sided hypergeometric over-representation with BH correction; measurable features in the selected patient matrix form the background. |
| How are shared TF and RNA-binding protein results assembled? | [shared_tf.py](../app/services/shared_tf.py), [shared_rbp.py](../app/services/shared_rbp.py) | [Shared-TF tests](../tests/test_shared_tf.py), [shared-RBP tests](../tests/test_shared_rbp.py); source-backed shared evidence is distinct from expression similarity. |
| Which interactions are drawn between input targets? | [source_network.py](../app/services/source_network.py), [relationships.py](../app/services/relationships.py) | Source-specific records, direction and molecule types; absent records do not become inferred edges. |
| How are per-query survival values reused? | [gene_set_survival.py](../app/services/gene_set_survival.py), [survival_cache.py](../app/services/survival_cache.py) | Exact-context, source/method-versioned caches; BH-FDR recalculated across evaluable queried targets. |
| What do drug relevance and FDA labels mean? | [evidence_annotations.py](../app/services/evidence_annotations.py), [gene_set.py](../app/services/gene_set.py) | Expression–AUC association, annotated target interaction, and approval matching remain separate evidence classes. |
| How is the result summary generated? | [resultSummary.js](../frontend/src/resultSummary.js) | Deterministic rules and [frontend tests](../frontend/tests/); no generated clinical recommendations. |

Survival is median-split and unadjusted. High is greater than the median; Low is
less than or equal to the median. HR is withheld for low-event or unstable fits.
Query-table FDR is not a genome-wide correction or the FDR family used for all
similar-feature annotations. See the output reference for the exact safeguards.

ChIP-Atlas antigens come from its “TFs and others” category; not all are verified
TFs. Near-TSS binding does not prove functional regulation or a regulatory sign.
Common downstream rows are target genes, not necessarily transcription factors.

## 3. Run source-only verification

Follow the dependency installation instructions in the [README](../README.md),
then run:

```bash
.venv/bin/python scripts/run_source_tests.py
cd frontend
npm ci
node --test tests/*.test.mjs
npm run lint
npm run build
```

The curated Python runner selects tests that use synthetic/in-memory fixtures
or inspect source contracts. It does not require the excluded clinical data,
relationship database, or runtime manifests. Frontend logic tests do not replace
browser integration testing or validate a complete real-data analysis.

## 4. Review real-data results

After provisioning and validating the runtime assets, run the data-dependent
suite and biological benchmarks documented in the README. Baseline cases are
in [accepted_queries.json](../tests/baselines/accepted_queries.json).

For each query, preserve the full JSON export, dataset and subtype selection,
measurement modality, TP53/stage filters, endpoint, warnings, missing-data
reasons, and multiple-testing family. Compare the single-target survival result
with the corresponding row in the multiple-target table under identical filters.
Never interpret a missing or unavailable result as a statistically negative one.

The single-target hyperlink launches a new analysis using the saved query
context; it does not identify an immutable stored full report. Preserve the
export and code/data versions for an immutable review record.

## 5. Known reproducibility and deployment boundaries

- Raw sources, patient/cell-line records, database files, caches, and images are
  intentionally excluded from Git. Their distribution requires separate review
  of applicable access conditions and upstream terms.
- Some original source exports have incomplete release metadata. The local
  snapshot date is not an upstream release identifier, and imported pathway
  scores are not evidence of an archived original scoring pipeline.
- TCGA and METABRIC are separate in the active UI. API pooled analyses are
  exploratory and not batch-adjusted meta-analyses.
- No clinical validation or independent prognostic/treatment-benefit claim is
  implied by a statistically significant exploratory association.
- The service has no built-in authentication. Keep it local or behind suitable
  access controls; code publication is not authorization to expose clinical data.
- Public deployment requires a separate dependency/security assessment. A
  successful source test or frontend build is not a security certification.

For interfaces and operational details, see the [API reference](backend-api-reference.md),
[architecture](project-architecture.md), and [Docker guide](docker-deployment.md).
