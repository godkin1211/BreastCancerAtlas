import assert from 'node:assert/strict';
import test from 'node:test';
import { BROWSE_SOURCES, normalizeBrowseState, browsePayloadMatches, browseSearchContext } from '../src/browseSources.js';

test('only TCGA supports protein; DepMap is dependency-only and CCLE is gene-only', () => {
  assert.deepEqual(BROWSE_SOURCES.map(s => [s.key, s.modalities]), [
    ['TCGA', ['gene_expression', 'protein_expression']], ['METABRIC', ['gene_expression']],
    ['CCLE', ['gene_expression']], ['DEPMAP', ['dependency']],
  ]);
  let state = { dataset: 'TCGA', targetModality: 'protein_expression', subtype: 'LumA', limit: 25 };
  state = normalizeBrowseState(state, { dataset: 'CCLE' });
  assert.equal(state.targetModality, 'gene_expression');
  assert.equal(state.dataset, 'CCLE');
  state = normalizeBrowseState(state, { dataset: 'DEPMAP' });
  assert.equal(state.targetModality, 'dependency');
  state = normalizeBrowseState(state, { dataset: 'TCGA' });
  assert.equal(state.targetModality, 'gene_expression');
});

test('stale responses are not presented under a different source or filter', () => {
  const state = { dataset: 'TCGA', targetModality: 'gene_expression', subtype: 'All', limit: 25 };
  const payload = { request: { dataset: 'TCGA', target_modality: 'gene_expression', subtype: 'All', limit: 25 } };
  assert.equal(browsePayloadMatches(payload, state), true);
  for (const patch of [{ dataset: 'CCLE' }, { targetModality: 'protein_expression' }, { subtype: 'LumA' }, { limit: 10 }]) {
    assert.equal(browsePayloadMatches(payload, { ...state, ...patch }), false);
  }
});

test('cell-source links preserve cell context without inventing a patient CCLE matrix', () => {
  assert.deepEqual(browseSearchContext({ dataset: 'DEPMAP', targetModality: 'dependency', subtype: 'HER2' }),
    { dataset: 'TCGA', subtype: 'All', ccleSubtype: 'HER2', targetModality: 'gene_expression' });
  assert.equal(browseSearchContext({ dataset: 'TCGA', targetModality: 'protein_expression', subtype: 'LumA' }).targetModality, 'protein_expression');
});
