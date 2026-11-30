// Links always describe the completed row's analysis, never draft UI controls.
export function singleTargetSurvivalHref(row) {
  const request = row.request || {};
  const params = new URLSearchParams({
    tab: 'search-single', target: row.gene, run: '1',
    datasets: (request.datasets || []).join(','),
    subtype: request.subtype || 'All', phenotype_subtype: request.subtype || 'All',
    target_modality: request.target_modality || 'gene_expression',
    survival_endpoint: request.survival_endpoint || 'OS',
  });
  if (Object.keys(request.mutation_filters || {}).length) params.set('mutation_filters', JSON.stringify(request.mutation_filters));
  if (Object.keys(request.stage_filters || {}).length) params.set('stage_filters', JSON.stringify(request.stage_filters));
  return `?${params.toString()}`;
}

export function survivalRowInterpretation(row) {
  if (row.status !== 'tested') return row.reason || 'Unavailable';
  if (!row.signal) return row.hazard_ratio === null || row.hazard_ratio === undefined
    ? 'HR unavailable; inspect event counts / limitations' : 'No directional signal at query-set FDR ≤ 0.05';
  return row.direction === 'unfavorable_high_expression'
    ? 'Higher expression associated with shorter survival'
    : row.direction === 'favorable_high_expression'
      ? 'Higher expression associated with longer survival' : 'Direction unavailable';
}
