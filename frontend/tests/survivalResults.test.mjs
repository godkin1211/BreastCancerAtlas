import assert from 'node:assert/strict';
import test from 'node:test';
import { singleTargetSurvivalHref, survivalRowInterpretation } from '../src/survivalResults.js';

test('single-target links preserve the completed survival context and auto-run', () => {
  const row = { gene: 'ESR1', request: { datasets: ['TCGA'], subtype: 'LumA', target_modality: 'protein_expression',
    survival_endpoint: 'DSS', mutation_filters: { TP53: 'MUT', TP53_variant_type: 'Nonsense mutation' }, stage_filters: { t_stage: ['T1', 'T2'] } } };
  const params = new URLSearchParams(singleTargetSurvivalHref(row));
  assert.equal(params.get('tab'), 'search-single');
  assert.equal(params.get('run'), '1');
  assert.equal(params.get('target'), 'ESR1');
  assert.equal(params.get('subtype'), 'LumA');
  assert.equal(params.get('phenotype_subtype'), 'LumA');
  assert.equal(params.get('target_modality'), 'protein_expression');
  assert.equal(params.get('survival_endpoint'), 'DSS');
  assert.deepEqual(JSON.parse(params.get('mutation_filters')), row.request.mutation_filters);
  assert.deepEqual(JSON.parse(params.get('stage_filters')), row.request.stage_filters);
});

test('survival interpretation does not give a direction from uncorrected p alone or absent HR', () => {
  assert.match(survivalRowInterpretation({ status: 'tested', hazard_ratio: 2, signal: false }), /No directional signal/);
  assert.match(survivalRowInterpretation({ status: 'tested', hazard_ratio: null, signal: false }), /HR unavailable/);
  assert.match(survivalRowInterpretation({ status: 'unavailable', reason: 'Not enough samples' }), /Not enough samples/);
  assert.match(survivalRowInterpretation({ status: 'tested', signal: true, direction: 'unfavorable_high_expression' }), /shorter survival/);
});

test('single-target links stay inside a prefixed deployment', () => {
  const href = singleTargetSurvivalHref({gene:'ESR1',request:{datasets:['TCGA']}});
  const url = new URL(href, 'https://example.org/BreastCancerAtlas/?tab=search-multi');
  assert.equal(url.pathname, '/BreastCancerAtlas/');
  assert.equal(url.searchParams.get('target'), 'ESR1');
});
