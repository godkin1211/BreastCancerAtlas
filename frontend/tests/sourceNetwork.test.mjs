import assert from 'node:assert/strict';
import test from 'node:test';
import { NETWORK_SOURCES, SOURCE_EVIDENCE_TYPES, sourceRoleDescription, sourceDirections, sourceNetworkRequest, layoutSourceNetwork, sourceNetworkFocus } from '../src/sourceNetwork.js';

test('each source labels its evidence type and RNA/protein role explicitly', () => {
  for (const source of ['STRING','IntAct']) assert.equal(SOURCE_EVIDENCE_TYPES[source].label, 'Protein–protein');
  for (const source of ['RNAInter','ENCORI','NPInter']) {
    assert.equal(SOURCE_EVIDENCE_TYPES[source].label, 'RNA–protein');
    assert.match(sourceRoleDescription(source, 'partners', 'input_rna'), /Inputs represent RNAs/);
    assert.match(sourceRoleDescription(source, 'partners', 'input_protein'), /Inputs represent proteins/);
    assert.match(sourceRoleDescription(source, 'among', 'input_protein'), /Click an edge/);
  }
  assert.equal(SOURCE_EVIDENCE_TYPES['ChIP-Atlas'].label, 'Protein–DNA binding');
  assert.match(SOURCE_EVIDENCE_TYPES.KnockTF.label, /perturbation/);
  assert.match(SOURCE_EVIDENCE_TYPES.KnockTF.detail, /not a physical binding network/);
});

test('sources and roles are separate', () => {
  assert.equal(NETWORK_SOURCES.length, 7);
  assert.deepEqual(sourceDirections('STRING').map(x=>x.value), ['both']);
  assert.deepEqual(sourceDirections('ChIP-Atlas').map(x=>x.value), ['upstream','downstream']);
  assert.deepEqual(sourceDirections('RNAInter').map(x=>x.value), ['input_rna','input_protein']);
});
test('request retains all query symbols and disables shared-only in input-only mode', () => {
  const controls = {source:'STRING',view:'among',direction:'both',sharedOnly:true,limit:20};
  assert.equal(sourceNetworkRequest(['A','B','UNMEASURED'],controls).shared_only,false);
  assert.equal(sourceNetworkRequest(['A','B'],controls,true).include_full_results,true);
});
test('layout preserves inputs and sizes partners by distinct input support', () => {
  const nodes = [{id:'A',is_input:true},{id:'B',is_input:true},{id:'X',is_input:false,matched_query_count:1},{id:'Y',is_input:false,matched_query_count:3}];
  const result=layoutSourceNetwork(nodes);
  assert.equal(result.nodes.length,4);
  assert.ok(result.nodes[3].size > result.nodes[2].size);
  assert.ok(result.nodes.every(n=>Number.isFinite(n.x)&&Number.isFinite(n.y)));
  assert.deepEqual([...sourceNetworkFocus({edges:[{source:'A',target:'Y'},{source:'B',target:'X'}]},'A')],['A','Y']);
});
