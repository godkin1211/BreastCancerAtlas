import assert from 'node:assert/strict';
import test from 'node:test';
import { sharedRbpNetwork, sharedRbpEdgeWidth } from '../src/inputTargetNetwork.js';

test('shared RBP view uses full pair counts, not truncated candidate results', () => {
  const network = sharedRbpNetwork({
    available: true, query_genes: ['A', 'B', 'C', 'NO_PROFILE'],
    results: [{ protein_gene: 'ONE' }],
    pairwise_edges: [
      { source: 'A', target: 'B', shared_rbp_count: 150, shared_rbps: ['ONE', 'TWO'] },
      { source: 'B', target: 'C', shared_rbp_count: 1 },
      { source: 'A', target: 'EXTERNAL', shared_rbp_count: 9 },
      { source: 'A', target: 'A', shared_rbp_count: 9 },
    ],
  });
  assert.equal(network.edges.length, 2);
  assert.equal(network.edges[0].shared_rbp_count, 150);
  assert.equal(network.nodes.find(n => n.id === 'B').degree, 2);
  assert.equal(network.nodes.find(n => n.id === 'NO_PROFILE').isolated, true);
  assert.equal(network.nodes.length, 4);
});

test('edge width is strictly monotonic even above the candidate display limit', () => {
  const counts = [0, 1, 2, 10, 100, 150, 1000];
  const widths = counts.map(sharedRbpEdgeWidth);
  assert.equal(widths[0], 0);
  assert.equal(widths[1], 2.5);
  widths.slice(1).forEach((width, i) => assert.ok(width > widths[i]));
});

test('unavailable evidence never invents shared edges', () => {
  assert.deepEqual(sharedRbpNetwork(null), { nodes: [], edges: [] });
  assert.equal(sharedRbpNetwork({ available: false, query_genes: ['A', 'B'], pairwise_edges: [{ source: 'A', target: 'B', shared_rbp_count: 1 }] }).edges.length, 0);
});
