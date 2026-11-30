// RBP projection counts come from the complete backend result, never the top-N list.
export function sharedRbpNetwork(payload) {
  const names = [...new Set(payload?.query_genes || [])];
  const allowed = new Set(names);
  const edges = payload?.available ? (payload.pairwise_edges || []).filter(edge =>
    allowed.has(edge.source) && allowed.has(edge.target) && edge.source !== edge.target && edge.shared_rbp_count > 0
  ) : [];
  const neighbors = new Map(names.map(name => [name, new Set()]));
  edges.forEach(edge => {
    neighbors.get(edge.source).add(edge.target);
    neighbors.get(edge.target).add(edge.source);
  });
  return {
    nodes: names.map(id => ({ id, node_type: 'rna', degree: neighbors.get(id).size, isolated: neighbors.get(id).size === 0 })),
    edges,
  };
}

export function sharedRbpEdgeWidth(count) {
  return count > 0 ? 1.5 + Math.log2(1 + count) : 0;
}
