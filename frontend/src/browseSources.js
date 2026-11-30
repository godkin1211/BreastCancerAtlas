export const BROWSE_SOURCES = [
  { key: 'TCGA', label: 'TCGA', modalities: ['gene_expression', 'protein_expression'] },
  { key: 'METABRIC', label: 'METABRIC', modalities: ['gene_expression'] },
  { key: 'CCLE', label: 'CCLE', modalities: ['gene_expression'] },
  { key: 'DEPMAP', label: 'DepMap', modalities: ['dependency'] },
];
export const BROWSE_MODALITIES = { gene_expression: 'Gene expression', protein_expression: 'Protein expression', dependency: 'Dependency (Chronos)' };

export function normalizeBrowseState(current, patch) {
  const next = { ...current, ...patch };
  const source = BROWSE_SOURCES.find((item) => item.key === next.dataset) || BROWSE_SOURCES[0];
  return { ...next, dataset: source.key, targetModality: source.modalities.includes(next.targetModality) ? next.targetModality : source.modalities[0] };
}

export function browsePayloadMatches(payload, state) {
  const request = payload?.request;
  return Boolean(request && request.dataset === state.dataset && request.subtype === state.subtype
    && request.target_modality === state.targetModality && request.limit === state.limit);
}

export function browseSearchContext(state) {
  const cellSource = ['CCLE', 'DEPMAP'].includes(state.dataset);
  return {
    dataset: cellSource ? 'TCGA' : state.dataset,
    subtype: cellSource ? 'All' : state.subtype,
    ccleSubtype: state.subtype,
    targetModality: state.targetModality === 'protein_expression' ? 'protein_expression' : 'gene_expression',
  };
}
