import assert from 'node:assert/strict';
import test from 'node:test';
import { buildResultSummary } from '../src/resultSummary.js';

const cards = (summary) => [...summary.highlights, ...summary.additionalFindings, ...summary.sharedTFFindings, ...summary.unavailable];
const card = (summary, id) => cards(summary).find((row) => row.id === id);
const block = (rows = []) => ({ top_positive: rows.filter((row) => row.r >= 0), top_negative: rows.filter((row) => row.r < 0) });
function single() {
  return {
    targetItems: ['ESR1'],
    correlation: {
      request: { target_items: ['ESR1'], datasets: ['TCGA'], subtype: 'LumA', ccle_subtype: 'All',
        mutation_filters: { TP53: 'WT' }, stage_filters: {}, target_modality: 'gene_expression', correlation_method: 'spearman' },
      cohort_definition: { contributing_patient_datasets: ['TCGA'], patient_subtype: 'LumA', patient_sample_count: 120, ccle_sample_count: 35 },
      result: {
        gene_gene: block([{ name: 'GATA3', r: 0.7, fdr: 0.001, n: 119 }]),
        gene_pathway: block([{ name: 'Example pathway', r: 0.6, fdr: 0.002, n: 120 }]),
        gene_drug: block([{ name: 'Drug A', r: -0.5, fdr: 0.01, n: 25 }]),
      },
    },
  };
}
function setResult() {
  return {
    targetType: 'gene_set',
    geneSet: {
      request: { target_items: ['ESR1', 'PGR', 'FOXA1'], datasets: ['TCGA'], subtype: 'All', ccle_subtype: 'LumA' },
      cohort_definition: { dataset: 'TCGA', subtype: 'All', sample_count: 200 },
      target_resolution: { requested_items: ['ESR1', 'PGR', 'FOXA1'], resolved_items: ['ESR1', 'PGR', 'FOXA1'], missing_items: [], unusable_items: [] },
      similarity: { pairwise: [{ feature_a: 'ESR1', feature_b: 'PGR', rho: 0.5, n: 200 }],
        similar_features: { support_threshold_rho: 0.3, minimum_shared_target_count: 2, shared_results: [
          { name: 'GATA3', supporting_target_count: 2, target_count: 3, supporting_targets: ['ESR1', 'FOXA1'], best_rho: 0.7 },
        ] } },
      pathway_enrichment: { background_feature_count: 20000, analyses: [
        { scope: 'all_inputs', results: [{ pathway_name: 'Pathway A', overlap_count: 2, query_gene_count: 3, overlap_genes: ['ESR1', 'PGR'], fdr: 0.003, source: 'Reactome' }] },
      ] },
      multi_target_drugs: { minimum_target_gene_count: 2, source: 'DGIdb / PRISM', results: [
        { drug_name: 'Drug A', target_gene_count: 2, matched_genes: ['ESR1', 'PGR'], approved: true },
      ] },
      shared_drug_sensitivity: { available: true, minimum_gene_count: 2, sensitivity_threshold: -0.3, results: [
        { drug_name: 'Drug B', sensitive_gene_count: 2, matched_genes: ['ESR1', 'FOXA1'], median_rho: -0.5, fdr_supported_gene_count: 0 },
      ] },
    },
  };
}
function annotation({ status = 'supported_signal', hr = 1.8, fdr = 0.02 } = {}) {
  return {
    request: { datasets: ['TCGA'], subtype: 'Basal-like', survival_endpoint: 'OS', prognostic_fdr_threshold: 0.1 },
    sources: { fda: { snapshot_date: '2026-08-01' } },
    genes: [{ gene_symbol: 'ESR1', prognosis: { status, dataset_results: [
      { dataset: 'TCGA', status: 'tested', signal: true, fdr, hazard_ratio: hr, hazard_ratio_ci: [1.2, 2.6], sample_count: 80 },
    ] } }],
    drugs: [],
  };
}

function withSharedTF() {
  const result = setResult();
  const matches = ['ESR1', 'FOXA1', 'PGR'];
  const pair = (tf, target) => ({ tf_gene: tf, target_gene: target, supporting_experiment_count: 10,
    total_experiment_count: 20, source_url: `https://example.org/${tf}` });
  result.geneSet.shared_tf_evidence = {
    available: true, evidence_source: 'ChIP-Atlas', minimum_query_count: 2,
    query_genes: ['ESR1', 'PGR', 'FOXA1'], query_tfs: ['ESR1', 'PGR', 'FOXA1'], available_tf_count: 25,
    source_metadata: [{ genome_build: 'hg38', tss_window_kb: 5, context_scope: 'generic_human', download_date: '2026-08-31' }],
    upstream: { status: 'ok', total_count: 24, returned_count: 1, limit: 1, results: [
      { gene: 'ESR1', matched_query_count: 3, matched_queries: matches, min_pair_experiments: 10,
        evidence: matches.map((gene) => pair('ESR1', gene)) },
    ] },
    downstream: { status: 'ok', total_count: 18175, returned_count: 1, limit: 1, results: [
      { gene: 'MTRNR2L8', matched_query_count: 3, matched_queries: matches, min_pair_experiments: 10,
        evidence: matches.map((gene) => pair(gene, 'MTRNR2L8')) },
    ] },
  };
  return result;
}

test('completed cohort and filters are retained even if draft controls change', () => {
  const summary = buildResultSummary(single(), { datasets: ['METABRIC'], subtype: 'HER2', mutationFilters: { TP53: 'MUT' } });
  assert.equal(summary.context.patient, 'TCGA · LumA');
  assert.equal(summary.context.mutationFilters, 'TP53: WT');
  assert.equal(summary.context.sampleCount, 120);
  assert.equal(summary.highlights.length, 3);
});

test('single pathway association cannot be described as enrichment', () => {
  const row = card(buildResultSummary(single()), 'pathways');
  assert.match(row.text, /associated with/);
  assert.doesNotMatch(row.text, /enriched|activated/);
  assert.equal(row.data.fdr, 0.002);
});

test('null FDR, self-reference and outlier-driven hits cannot become supported highlights', () => {
  const result = single();
  result.correlation.result.gene_gene = block([
    { name: 'ESR1', r: 1, fdr: 0, is_self_correlation: true },
    { name: 'MISSING_FDR', r: 0.9, fdr: null },
    { name: 'OUTLIER', r: 0.99, fdr: 0.00001, outlier_driven: true },
    { name: 'SPARSE', r: 0.8, fdr: 0.001, support_note: 'Sparse' },
  ]);
  assert.equal(card(buildResultSummary(result), 'correlations').status, 'no_support');
});

test('stricter display FDR and patient replication filters update the summary', () => {
  const result = single();
  result.correlation.result.gene_gene.top_positive[0].consensus_tier = 'weak';
  assert.equal(card(buildResultSummary(result, { fdrFilter: '0.0001' }), 'correlations').status, 'no_support');
  assert.equal(card(buildResultSummary(result, { supportFilter: 'replicated' }), 'correlations').status, 'no_support');
});

test('empty results and missing analysis are distinct', () => {
  const result = single();
  result.correlation.result.gene_pathway = block();
  delete result.correlation.result.gene_gene;
  const summary = buildResultSummary(result);
  assert.equal(card(summary, 'pathways').status, 'no_support');
  assert.equal(card(summary, 'correlations').status, 'unavailable');
  assert.match(card(summary, 'pathways').text, /returned/);
});

test('set enrichment is restricted to the actual tested group and overlap', () => {
  const result = setResult();
  const analysis = result.geneSet.pathway_enrichment.analyses[0];
  analysis.scope = 'cluster';
  analysis.cluster_id = 2;
  analysis.results[0].query_gene_count = 2;
  const row = card(buildResultSummary(result), 'pathways');
  assert.match(row.text, /Group 2 within the input set/);
  assert.match(row.text, /2\/2/);
  assert.equal(row.status, 'supported');
});

test('nonsignificant pathway membership does not become an enrichment finding', () => {
  const result = setResult();
  result.geneSet.pathway_enrichment.analyses[0].results[0].fdr = 0.2;
  assert.equal(card(buildResultSummary(result), 'pathways').status, 'no_support');
});

test('similarity screen and sensitivity with no FDR support stay exploratory', () => {
  const summary = buildResultSummary(setResult());
  assert.equal(card(summary, 'similarity').status, 'exploratory');
  const sensitivity = card(summary, 'sensitivity');
  assert.equal(sensitivity.status, 'exploratory');
  assert.match(sensitivity.evidence.join(' '), /0\/2 associations/);
  assert.equal(sensitivity.source, 'CCLE · LumA');
});

test('missing pairs used for clustering are not interpreted as measured rho=0', () => {
  const result = setResult();
  result.geneSet.warnings = ['Some pairwise correlations were unavailable and were assigned rho=0 for clustering.'];
  assert.match(card(buildResultSummary(result), 'similarity').evidence.join(' '), /interpretable pairwise summary is unavailable/);
});

test('generic drug approval flags do not establish FDA verification', () => {
  const result = setResult();
  assert.match(card(buildResultSummary(result), 'drug-targets').evidence[0], /FDA status is unverified/);
  result.evidenceAnnotations = annotation();
  result.evidenceAnnotations.drugs = [{ query_name: 'Drug A', fda_status: 'verified_approved', snapshot_date: '2026-08-01' }];
  const evidence = card(buildResultSummary(result), 'drug-targets').evidence[0];
  assert.match(evidence, /snapshot 2026-08-01/);
  assert.match(evidence, /indication or suitability.*not established/);
});

test('prognosis reports actual phenotype context and effect direction', () => {
  const result = single();
  result.evidenceAnnotations = annotation();
  const row = card(buildResultSummary(result), 'prognosis');
  assert.match(row.text, /shorter OS/);
  assert.equal(row.source, 'TCGA · Basal-like · OS');
  assert.match(row.evidence[0], /HR=1.800/);
  assert.match(row.evidence[0], /n=80/);
});

test('conflicting prognosis cannot be given one direction', () => {
  const result = single();
  result.evidenceAnnotations = annotation({ status: 'discordant' });
  const row = card(buildResultSummary(result), 'prognosis');
  assert.equal(row.status, 'mixed');
  assert.doesNotMatch(row.text, /shorter|longer/);
});

test('failed annotation refresh never reuses stale prognosis or FDA verification', () => {
  const result = setResult();
  result.evidenceAnnotations = annotation();
  result.evidenceAnnotations.drugs = [{ query_name: 'Drug A', fda_status: 'verified_approved' }];
  result.evidenceAnnotationError = 'Update failed';
  const summary = buildResultSummary(result);
  assert.equal(card(summary, 'prognosis').status, 'failed');
  assert.match(card(summary, 'drug-targets').evidence[0], /unverified or unavailable/);
  assert.ok(summary.warnings.includes('Update failed'));
});

test('unmeasured inputs and truncated rows are not counted as all database results', () => {
  const result = setResult();
  result.geneSet.target_resolution.requested_items.push('MISSING');
  result.geneSet.target_resolution.missing_items.push('MISSING');
  const summary = buildResultSummary(result);
  assert.equal(summary.context.requested.length, 4);
  assert.equal(summary.context.inputs.length, 3);
  assert.match(summary.warnings.join(' '), /Not measured.*MISSING/);
  assert.match(summary.method, /top-result limits apply/);
});

test('protein query does not substitute cell-line RNA associations', () => {
  const result = single();
  result.correlation.request.target_modality = 'protein_expression';
  assert.equal(card(buildResultSummary(result), 'sensitivity').status, 'unavailable');
});

test('fatal analysis errors do not produce a summary', () => {
  assert.equal(buildResultSummary(null), null);
  assert.equal(buildResultSummary({ error: 'Analysis failed' }), null);
});

test('legacy response without direct similarity is unavailable, not a negative result', () => {
  const result = setResult();
  delete result.geneSet.similarity.similar_features;
  assert.equal(card(buildResultSummary(result), 'similarity').status, 'unavailable');
});

test('shared TF summaries preserve direction, full match counts and representative evidence', () => {
  const result = withSharedTF();
  const summary = buildResultSummary(result);
  const upstream = card(summary, 'shared-tf-upstream');
  const downstream = card(summary, 'shared-tf-downstream');
  assert.equal(summary.version, '1.2');
  assert.equal(summary.sharedTFFindings.length, 2);
  assert.equal(summary.highlights.length, 3);
  assert.equal(upstream.status, 'binding');
  assert.equal(downstream.status, 'binding');
  assert.match(upstream.text, /^24 shared upstream TFs/);
  assert.match(upstream.evidence[0], /ESR1 → ESR1, FOXA1, PGR \(3\/3 requested query genes\)/);
  assert.match(downstream.text, /18,175 candidate downstream genes/);
  assert.match(downstream.evidence[0], /ESR1, FOXA1, PGR → MTRNR2L8 \(3\/3 query antigens\)/);
  assert.match(downstream.evidence[0], /18,175 total shared matches; 1 top-ranked results returned/);
  assert.equal(downstream.data.representative, result.geneSet.shared_tf_evidence.downstream.results[0]);
  assert.match(downstream.evidence.join(' '), /not necessarily TFs/);
  assert.match(upstream.evidence.join(' '), /does not establish functional regulation/);
  assert.match(upstream.evidence.join(' '), /25 ChIP-Atlas antigens with binding evidence/);
  assert.match(upstream.evidence.join(' '), /other binding proteins/);
  assert.doesNotMatch(upstream.source, /TCGA|LumA/);
});

test('TF lookup scope and denominators include requested but unmeasured queries', () => {
  const result = withSharedTF();
  result.geneSet.shared_tf_evidence.query_genes.push('MISSING');
  result.geneSet.target_resolution.requested_items.push('MISSING');
  result.geneSet.target_resolution.missing_items.push('MISSING');
  const summary = buildResultSummary(result, { subtype: 'HER2', mutationFilters: { TP53: 'MUT' }, fdrFilter: '0.0001' });
  assert.equal(summary.context.inputs.length, 3);
  assert.equal(summary.context.sharedTFQueries.length, 4);
  assert.match(card(summary, 'shared-tf-upstream').evidence[0], /3\/4 requested query genes/);
  assert.match(card(summary, 'shared-tf-downstream').text, /3\/4 requested queries/);
  assert.match(card(summary, 'shared-tf-downstream').evidence[0], /3\/3 query antigens/);
  assert.match(card(summary, 'shared-tf-upstream').evidence.join(' '), /not filtered by patient cohort/);
});

test('insufficient query TFs are distinguished from no common downstream matches', () => {
  const result = withSharedTF();
  for (const queryTFs of [[], ['ESR1']]) {
    result.geneSet.shared_tf_evidence.query_tfs = queryTFs;
    result.geneSet.shared_tf_evidence.downstream = { status: 'insufficient_query_tfs', total_count: 0, results: [] };
    const row = card(buildResultSummary(result), 'shared-tf-downstream');
    assert.equal(row.status, 'insufficient_inputs');
    assert.match(row.text, new RegExp(`${queryTFs.length}/3 requested queries`));
    assert.match(row.evidence.join(' '), /not proof.*absent/);
  }
  result.geneSet.shared_tf_evidence.query_tfs = ['ESR1', 'PGR'];
  result.geneSet.shared_tf_evidence.downstream.status = 'no_shared_matches';
  const row = card(buildResultSummary(result), 'shared-tf-downstream');
  assert.equal(row.status, 'no_support');
  assert.match(row.text, /at least 2 of the 2 query antigens/);
});

test('zero shared upstream matches do not imply missing source data or a non-TF classification', () => {
  const result = withSharedTF();
  result.geneSet.shared_tf_evidence.upstream = { status: 'no_shared_matches', total_count: 0, results: [] };
  const row = card(buildResultSummary(result), 'shared-tf-upstream');
  assert.equal(row.status, 'no_support');
  assert.match(row.text, /in the local ChIP-Atlas snapshot/);
  assert.match(row.evidence.join(' '), /does not classify an input as a non-TF/);
});

test('missing or unavailable TF data cannot reuse stale counts or invent zero matches', () => {
  const legacy = buildResultSummary(setResult());
  assert.ok(legacy.sharedTFFindings.every((row) => row.status === 'unavailable'));
  const result = withSharedTF();
  result.geneSet.shared_tf_evidence.available = false;
  result.geneSet.shared_tf_evidence.warnings = ['Shared TF table unavailable'];
  const summary = buildResultSummary(result);
  assert.ok(summary.sharedTFFindings.every((row) => row.status === 'unavailable'));
  assert.ok(summary.warnings.includes('Shared TF table unavailable'));
  assert.doesNotMatch(summary.sharedTFFindings.map((row) => row.text).join(' '), /24 shared|18,175|No upstream TF|No downstream target/);
});

test('duplicate queries and experiments cannot satisfy the two-distinct-query threshold', () => {
  const result = withSharedTF();
  const row = result.geneSet.shared_tf_evidence.upstream.results[0];
  row.matched_queries = ['ESR1', 'ESR1'];
  row.matched_query_count = 2;
  row.evidence = Array(20).fill(row.evidence[0]);
  assert.equal(card(buildResultSummary(result), 'shared-tf-upstream').status, 'unavailable');
});

test('reversed, non-query or nonpositive binding pairs are not promoted to shared evidence', () => {
  for (const change of [
    (row) => { row.evidence = row.evidence.map((pair) => ({ ...pair, tf_gene: pair.target_gene, target_gene: pair.tf_gene })); },
    (row) => { row.matched_queries[0] = 'NON_QUERY'; },
    (row) => { row.evidence.forEach((pair) => { pair.supporting_experiment_count = 0; }); },
  ]) {
    const result = withSharedTF();
    change(result.geneSet.shared_tf_evidence.downstream.results[0]);
    assert.equal(card(buildResultSummary(result), 'shared-tf-downstream').status, 'unavailable');
  }
});

test('missing total count is not replaced with the top-result count', () => {
  const result = withSharedTF();
  delete result.geneSet.shared_tf_evidence.downstream.total_count;
  const row = card(buildResultSummary(result), 'shared-tf-downstream');
  assert.equal(row.status, 'binding');
  assert.match(row.text, /1 returned candidate downstream genes/);
  assert.match(row.evidence[0], /total shared-match count is unavailable/);
  assert.equal(row.data.total_count, null);
});

test('shared TF binding can headline otherwise unsupported set results but never single-target results', () => {
  const result = withSharedTF();
  result.geneSet.pathway_enrichment.analyses = [];
  result.geneSet.similarity.similar_features.shared_results = [];
  result.geneSet.multi_target_drugs.results = [];
  result.geneSet.shared_drug_sensitivity.results = [];
  assert.match(buildResultSummary(result).headline, /^24 shared upstream TFs/);
  assert.deepEqual(buildResultSummary(single()).sharedTFFindings, []);
});

test('multiple-target prognosis uses the new query-only survival table, not annotation FDR', () => {
  const result = setResult();
  result.evidenceAnnotations = annotation({ hr: 0.5 });
  result.geneSet.survival = {
    request: { datasets: ['TCGA'], subtype: 'LumA', survival_endpoint: 'DSS', mutation_filters: { TP53: 'MUT' } },
    requested_count: 3, fdr_family_size: 2, fdr_threshold: .05,
    results: [{ gene: 'PGR', status: 'tested', signal: true, fdr: .03, hazard_ratio: 2,
      hazard_ratio_ci: [1.2, 3], sample_count: 100, event_count: 60 }],
  };
  const row = card(buildResultSummary(result), 'prognosis');
  assert.equal(row.title, 'Query-target survival');
  assert.equal(row.source, 'TCGA · LumA · DSS');
  assert.match(row.text, /PGR.*shorter DSS/);
  assert.match(row.evidence.join(' '), /2 evaluable query targets only/);
  result.geneSet.survival.results[0].hazard_ratio = null;
  assert.equal(card(buildResultSummary(result), 'prognosis').status, 'no_support');
});
