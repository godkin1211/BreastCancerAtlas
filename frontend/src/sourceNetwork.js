export const NETWORK_SOURCES = ['STRING', 'IntAct', 'ChIP-Atlas', 'KnockTF', 'RNAInter', 'ENCORI', 'NPInter'];
export const SOURCE_EVIDENCE_TYPES = {
  STRING: { label: 'Protein–protein', detail: 'Protein associations; not necessarily direct physical binding.' },
  IntAct: { label: 'Protein–protein', detail: 'Source-recorded protein interactions; no regulatory direction is inferred.' },
  'ChIP-Atlas': { label: 'Protein–DNA binding', detail: 'Binding protein → DNA near a gene’s TSS; not proof of activation or repression.' },
  KnockTF: { label: 'TF perturbation → gene response', shortLabel: 'TF perturbation', detail: 'Gene-expression responses after TF perturbation; not a physical binding network.' },
  RNAInter: { label: 'RNA–protein', detail: 'Only RNA–protein records from RNAInter are used in this view.' },
  ENCORI: { label: 'RNA–protein', detail: 'Only RNA–protein records from ENCORI are used in this view.' },
  NPInter: { label: 'RNA–protein', detail: 'Only RNA–protein records from NPInter are used in this view.' },
};

export function sourceRoleDescription(source, view, direction) {
  if (['RNAInter', 'ENCORI', 'NPInter'].includes(source)) {
    if (view === 'among') return 'Input-to-input edges link an RNA to a protein. Click an edge to see which endpoint has each role.';
    return direction === 'input_protein'
      ? 'Inputs represent proteins; external partners represent RNAs.'
      : 'Inputs represent RNAs; external partners represent proteins.';
  }
  return SOURCE_EVIDENCE_TYPES[source]?.detail || '';
}
export function sourceDirections(source) {
  if (['ChIP-Atlas', 'KnockTF'].includes(source)) return [
    { value: 'upstream', label: source === 'ChIP-Atlas' ? 'Binding proteins → input genes' : 'Perturbed TFs → input genes' },
    { value: 'downstream', label: source === 'ChIP-Atlas' ? 'Input proteins → bound genes' : 'Perturbed inputs → responding genes' },
  ];
  if (['RNAInter', 'ENCORI', 'NPInter'].includes(source)) return [
    { value: 'input_rna', label: 'Inputs as RNA · protein partners' },
    { value: 'input_protein', label: 'Inputs as protein · RNA partners' },
  ];
  return [{ value: 'both', label: 'Undirected protein partners' }];
}

export function sourceNetworkRequest(targets, controls, full = false) {
  return {
    target_items: targets, source: controls.source, view: controls.view,
    direction: controls.direction, shared_only: controls.view === 'partners' && controls.sharedOnly,
    partner_limit: controls.limit, include_full_results: full,
  };
}

export function layoutSourceNetwork(nodes) {
  const inputs = nodes.filter(n => n.is_input);
  const partners = nodes.filter(n => !n.is_input);
  const size = Math.max(560, Math.min(900, partners.length * 15));
  const width = Math.max(760, size);
  const place = (items, radius, input) => items.map((node, i) => {
    const angle = -Math.PI / 2 + 2 * Math.PI * i / items.length;
    return { ...node, x: width / 2 + radius * Math.cos(angle), y: size / 2 + radius * Math.sin(angle),
      size: input ? (inputs.length > 15 ? 12 : 18) : Math.min(24, 9 + 2 * Math.sqrt(node.matched_query_count || 1)) };
  });
  return { width, height: size, nodes: [
    ...place(inputs, partners.length ? size * .20 : size * .34, true),
    ...place(partners, size * .40, false),
  ] };
}

export function sourceNetworkFocus(payload, focus) {
  if (!focus) return null;
  const visible = new Set([focus]);
  (payload?.edges || []).forEach(e => {
    if (e.source === focus) visible.add(e.target);
    if (e.target === focus) visible.add(e.source);
  });
  return visible;
}
