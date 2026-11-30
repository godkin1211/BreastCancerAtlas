// Rule-based interpretation of completed responses. No extra analysis or network calls.
const number = (value) => value !== null && value !== undefined && value !== ''
  && Number.isFinite(Number(value)) ? Number(value) : null;
const fmt = (value) => number(value) === null ? 'NA' : Number(value).toFixed(3);
const sig = (value) => number(value) === null ? 'NA'
  : Number(value) === 0 ? '≈0'
    : Number(value) < 0.001 ? Number(value).toExponential(2) : Number(value).toFixed(3);
const unique = (values) => [...new Set(values.filter(Boolean))];
const symbols = (items) => unique((items || []).map((item) => String(item).toUpperCase()));
const shortList = (items) => items.slice(0, 4).join(', ') + (items.length > 4 ? ` (+${items.length - 4} more)` : '');
const median = (values) => {
  const sorted = [...values].sort((a, b) => a - b);
  const middle = Math.floor(sorted.length / 2);
  return sorted.length ? (sorted[middle] + sorted[Math.floor((sorted.length - 1) / 2)]) / 2 : null;
};
const drugKey = (value) => String(value || '').replace(/\s*\((?:PRISM|CTRP):[^)]+\)\s*$/i, '')
  .toUpperCase().replace(/[^A-Z0-9]+/g, '');

function finding(id, title, status, text, source, evidence = [], data = null, priority = 0) {
  return { id, title, status, text, source, evidence, data, priority };
}

function responseRows(block) {
  return [...new Map([
    ...(block?.top_positive || []), ...(block?.top_negative || []),
  ].filter((row) => row.name).map((row) => [row.name, row])).values()];
}

function passesDisplayFilters(row, filters) {
  if (filters.fdrFilter && filters.fdrFilter !== 'all'
    && (number(row.fdr) === null || number(row.fdr) > Number(filters.fdrFilter))) return false;
  if (filters.supportFilter === 'supported' && (row.support_note || row.outlier_driven)) return false;
  if (filters.supportFilter === 'replicated' && row.consensus_tier && row.consensus_tier !== 'strong') return false;
  return true;
}

function correlationFinding(result, filters, type, inputs, patientSource) {
  const isPathway = type === 'pathways';
  const block = result.correlation?.result?.[isPathway ? 'gene_pathway' : 'gene_gene'];
  const title = isPathway ? 'Pathway associations' : 'Related molecules';
  if (!block) return finding(type, title, 'unavailable', 'This association analysis is unavailable.', patientSource);
  const threshold = Math.max(number(result.correlation?.request?.r_threshold) ?? 0.3, 0.3);
  const fdr = Math.min(number(filters.fdrFilter) ?? 0.05, 0.05);
  const rows = responseRows(block).filter((row) => !row.is_self_correlation && !inputs.includes(String(row.name).toUpperCase()));
  const supported = rows.filter((row) => passesDisplayFilters(row, filters)
    && number(row.r) !== null && Math.abs(row.r) >= threshold
    && number(row.fdr) !== null && row.fdr <= fdr && !row.outlier_driven && !row.support_note)
    .sort((a, b) => a.fdr - b.fdr || Math.abs(b.r) - Math.abs(a.r));
  const method = result.correlation?.method?.correlation || result.correlation?.request?.correlation_method || 'Correlation';
  if (!supported.length) return finding(type, title, 'no_support',
    `No returned ${isPathway ? 'pathway-score' : 'molecular'} association meets the summary criteria under the current display filters.`,
    patientSource, [`|r| ≥ ${fmt(threshold)}; FDR ≤ ${sig(fdr)}; sparse or outlier-driven rows excluded.`,
      'This statement covers returned results, not a new scan of all measured features.']);
  const row = supported[0];
  const label = inputs.length === 1 ? inputs[0] : 'The input score';
  const measure = result.correlation?.request?.target_modality === 'protein_expression' ? 'protein abundance' : 'expression';
  return finding(type, title, 'supported',
    isPathway
      ? `${label} is ${row.r > 0 ? 'positively' : 'negatively'} associated with the ${row.name} pathway score.`
      : `${row.name} shows ${row.r > 0 ? 'similar' : 'opposite'} ${measure} changes to ${label} across patients.`,
    [patientSource, row.source].filter(Boolean).join(' · '),
    [`${method} r=${fmt(row.r)}; FDR=${sig(row.fdr)}; paired n=${row.n ?? 'NA'}.`,
      isPathway ? 'This is a pathway-score association; enrichment and pathway activation were not established.'
        : 'Co-variation does not establish a physical interaction or causal relationship.'], row, isPathway ? 90 : 65);
}

function setSimilarityFinding(payload, source) {
  const similarity = payload.similarity;
  if (!similarity) return finding('similarity', 'Shared expression patterns', 'unavailable', 'Profile similarity is unavailable.', source);
  if (!similarity.similar_features) return finding('similarity', 'Shared expression patterns', 'unavailable',
    'Direct per-input similarity was not returned by the analysis service.', source);
  const threshold = number(similarity.similar_features?.support_threshold_rho) ?? 0.3;
  const minimum = number(similarity.similar_features?.minimum_shared_target_count) ?? 2;
  const rows = (similarity.similar_features?.shared_results || [])
    .filter((row) => row.supporting_target_count >= minimum)
    .sort((a, b) => b.supporting_target_count - a.supporting_target_count
      || (b.mean_rho_supported_targets ?? -1) - (a.mean_rho_supported_targets ?? -1));
  // Pairwise rho may have been imputed for clustering; do not interpret imputed entries.
  const unavailablePairs = (payload.warnings || []).some((text) => /assigned rho=0/i.test(text));
  const pairs = unavailablePairs ? [] : (similarity.pairwise || [])
    .filter((row) => number(row.rho) !== null && row.n >= 5);
  const pairNote = pairs.length
    ? `Median input-pair rho=${fmt(median(pairs.map((row) => Number(row.rho))))} across ${pairs.length} evaluable pairs.`
    : 'A complete interpretable pairwise summary is unavailable after filtering.';
  if (!rows.length) return finding('similarity', 'Shared expression patterns', 'no_support',
    `No returned candidate reaches rho ≥ ${fmt(threshold)} with at least ${minimum} inputs. Individual-target matches can still be inspected.`,
    source, [pairNote, 'A single retained cluster alone does not establish a coherent biological group.']);
  const row = rows[0];
  const measure = payload.request?.target_modality === 'protein_expression' ? 'protein abundance' : 'expression';
  return finding('similarity', 'Shared expression patterns', 'exploratory',
    `${row.name} has a similar ${measure} pattern to ${row.supporting_target_count}/${row.target_count} inputs (${shortList(row.supporting_targets || [])}).`,
    source, [`Direct per-input Spearman rho ≥ ${fmt(threshold)}; best rho=${fmt(row.best_rho)}.`, pairNote,
      'An effect-size screen; statistical significance and physical interaction are not inferred.'], row, 75);
}

function enrichmentFinding(payload, source) {
  const analyses = payload.pathway_enrichment?.analyses;
  if (!analyses) return finding('pathways', 'Pathway enrichment', 'unavailable', 'Pathway enrichment is unavailable.', source);
  const rows = analyses.flatMap((analysis) => (analysis.results || []).map((row) => ({ ...row, scope: analysis.scope, cluster_id: analysis.cluster_id })))
    .filter((row) => number(row.fdr) !== null && row.fdr <= 0.05 && row.overlap_count >= 2)
    .sort((a, b) => Number(b.scope === 'all_inputs') - Number(a.scope === 'all_inputs') || a.fdr - b.fdr);
  if (!rows.length) return finding('pathways', 'Pathway enrichment', 'no_support',
    'No returned pathway meets FDR ≤ 0.05 with at least two overlapping inputs.', source,
    ['Shared pathway membership can still be present without meeting the enrichment threshold.']);
  const row = rows[0];
  const scope = row.scope === 'all_inputs' ? 'The input set' : `Group ${row.cluster_id} within the input set`;
  return finding('pathways', 'Pathway enrichment', 'supported',
    `${scope} is enriched for ${row.pathway_name}; ${row.overlap_count}/${row.query_gene_count} targets overlap.`,
    [source, row.source].filter(Boolean).join(' · '),
    [`FDR=${sig(row.fdr)}; overlapping inputs: ${(row.overlap_genes || []).join(', ')}.`,
      `Hypergeometric ORA; FDR=${sig(row.fdr)}; measured background=${payload.pathway_enrichment.background_feature_count ?? 'NA'}.`,
      'Enrichment identifies representation in this gene set, not pathway activation.'], row, 100);
}

function sharedTFFinding(payload, direction) {
  const shared = payload.shared_tf_evidence;
  const upstream = direction === 'upstream';
  const id = `shared-tf-${direction}`;
  const title = upstream ? 'Shared upstream TFs' : 'Shared downstream target genes';
  const source = 'ChIP-Atlas · source-wide binding evidence';
  const block = shared?.[direction];
  const queries = symbols(shared?.query_genes || payload.target_resolution?.requested_items || payload.request?.target_items);
  const queryTFs = symbols(shared?.query_tfs).filter((gene) => queries.includes(gene));
  const minimum = Math.max(2, number(shared?.minimum_query_count) ?? 2);
  const eligible = upstream ? queries : queryTFs;
  const count = (value) => Number(value).toLocaleString('en-US');
  const total = number(block?.total_count);
  const totalKnown = Number.isInteger(total) && total >= 0;
  const returned = block?.results?.length ?? 0;
  const data = {
    direction, query_genes: queries, query_tfs: queryTFs,
    minimum_query_count: minimum, total_count: totalKnown ? total : null,
    returned_count: returned, available_tf_count: shared?.available_tf_count ?? null,
    source_metadata: shared?.source_metadata || [],
  };
  const limitations = [
    'All requested gene symbols are looked up, including inputs without usable measured profiles. These source-wide records are not filtered by patient cohort, subtype, TP53/stage filters or the similarity-view selector.',
    'Near-TSS binding does not establish functional regulation, activation, repression or causality. No significance/FDR threshold is applied; broad overlaps can occur.',
    `${number(shared?.available_tf_count) === null ? 'Coverage follows the imported ChIP-Atlas snapshot' : `The snapshot covers ${count(shared.available_tf_count)} ChIP-Atlas antigens with binding evidence`}. The source category “TFs and others” includes transcription factors and other binding proteins; absent evidence does not classify an input as a non-TF or exclude binding.`,
    ...(upstream ? [] : ['Downstream target genes are not necessarily TFs.']),
  ];
  if (!shared?.available || !block || block.status === 'unavailable') {
    return finding(id, title, 'unavailable',
      'Shared TF binding evidence is unavailable for this completed result; absence of a result is not evidence of no shared binding.',
      source, ['No shared-match count can be interpreted.', ...(shared?.warnings || []), ...limitations], data);
  }
  if (!upstream && (block.status === 'insufficient_query_tfs' || queryTFs.length < minimum)) {
    return finding(id, title, 'insufficient_inputs',
      `${queryTFs.length}/${queries.length} requested queries have antigen binding evidence${queryTFs.length ? ` (${shortList(queryTFs)})` : ''}. At least ${minimum} query binding proteins are needed to report shared downstream targets.`,
      source, ['Insufficient query-antigen coverage, not proof that shared downstream regulation is absent.', ...limitations], data);
  }
  if (block.status === 'no_shared_matches' && total === 0 && returned === 0) {
    return finding(id, title, 'no_support',
      upstream
        ? `No upstream TF / binding protein has binding support near at least ${minimum} distinct query genes in the local ChIP-Atlas snapshot.`
        : `No downstream target gene has binding support from at least ${minimum} of the ${queryTFs.length} query antigens in the local ChIP-Atlas snapshot.`,
      source, ['0 shared matches in the available local source data.', ...limitations], data);
  }
  // Preserve the backend ranking; repeated queries/experiments never create extra query support.
  const row = (block.results || []).find((candidate) => {
    const matches = symbols(candidate.matched_queries);
    return candidate.gene && matches.length >= minimum && matches.length === number(candidate.matched_query_count)
      && matches.every((query) => eligible.includes(query) && (candidate.evidence || []).some((pair) =>
        number(pair.supporting_experiment_count) > 0
        && (upstream ? pair.tf_gene === candidate.gene && pair.target_gene === query
          : pair.target_gene === candidate.gene && pair.tf_gene === query)));
  });
  if (!row || (totalKnown && total < returned)) {
    return finding(id, title, 'unavailable',
      'The returned TF evidence is incomplete or inconsistent; no shared-binding example can be summarized.',
      source, ['Inspect the detailed result before interpreting the reported counts.', ...limitations], data);
  }
  const matches = symbols(row.matched_queries);
  const matchesLabel = totalKnown ? count(total) : `${count(returned)} returned`;
  const countNote = totalKnown
    ? `${count(total)} total shared matches; ${count(returned)} top-ranked results returned.`
    : `${count(returned)} results returned; the total shared-match count is unavailable.`;
  return finding(id, title, 'binding',
    upstream
      ? `${matchesLabel} shared upstream TFs / binding proteins have binding support near at least ${minimum} distinct query genes.`
      : `${queryTFs.length}/${queries.length} requested queries have antigen binding evidence (${shortList(queryTFs)}). ${matchesLabel} candidate downstream genes have binding support from at least ${minimum} query binding proteins.`,
    source, [
      `First-ranked: ${upstream ? `${row.gene} → ${shortList(matches)}` : `${shortList(matches)} → ${row.gene}`} (${matches.length}/${eligible.length} ${upstream ? 'requested query genes' : 'query antigens'}). ${countNote}`,
      `Minimum supporting experiments per matched pair: ${number(row.min_pair_experiments) === null ? 'NA' : count(row.min_pair_experiments)}. Experiment counts are not distinct query counts.`,
      'The representative follows the detailed table ranking: matched-query count, minimum supporting experiments per pair, summed pair-level experiment counts, then gene symbol. It is not a ranking of proven regulatory importance.',
      ...limitations,
    ], { ...data, representative: row });
}

function prognosisFinding(result, inputs) {
  if (result.geneSet?.survival) {
    const table = result.geneSet.survival;
    const request = table.request || {};
    const source = `${(request.datasets || []).join(' + ')} · ${request.subtype || 'All'} · ${request.survival_endpoint || 'OS'}`;
    const tested = (table.results || []).filter((row) => row.status === 'tested');
    const signals = tested.filter((row) => row.signal && number(row.fdr) !== null
      && row.fdr <= (table.fdr_threshold ?? 0.05) && number(row.hazard_ratio) !== null && row.hazard_ratio > 0)
      .sort((a, b) => a.fdr - b.fdr);
    const notes = [
      `${tested.length}/${table.requested_count} queries evaluated; BH-FDR across ${table.fdr_family_size} evaluable query targets only (not similar-feature annotations or all precomputed genes).`,
      'Independent unadjusted median-split log-rank/Cox analyses; High (> median) versus Low (≤ median). Low-event or unstable HR estimates are withheld.',
      `TP53: ${filterText(request.mutation_filters)}; stage: ${filterText(request.stage_filters)}.`,
      'Each query link opens its single-target result with the same cohort and endpoint. These associations are exploratory, not validated prognostic biomarkers.',
    ];
    if (!signals.length) return finding('prognosis', 'Query-target survival', tested.length ? 'no_support' : 'unavailable',
      tested.length ? 'No query target meets query-set FDR ≤ 0.05 with an estimable directional hazard ratio.'
        : 'No query target has an evaluable survival result in this cohort and endpoint.', source, notes);
    const row = signals[0];
    return finding('prognosis', 'Query-target survival', 'exploratory',
      `Higher ${row.gene} ${request.target_modality === 'protein_expression' ? 'protein abundance' : 'expression'} is associated with ${row.hazard_ratio > 1 ? 'shorter' : 'longer'} ${request.survival_endpoint || 'survival'} in this cohort.`,
      source, [`HR=${fmt(row.hazard_ratio)} (95% CI ${(row.hazard_ratio_ci || []).map(fmt).join('–')}); query-set FDR=${sig(row.fdr)}; n=${row.sample_count}; events=${row.event_count}.`, ...notes], row, 85);
  }
  const annotations = result.evidenceAnnotationError ? null : result.evidenceAnnotations;
  const request = annotations?.request || {};
  const source = `${(request.datasets || []).join(' + ') || 'Patient data'} · ${request.subtype || 'All'} · ${request.survival_endpoint || 'survival'}`;
  if (!annotations) return finding('prognosis', 'Prognosis', result.evidenceAnnotationError || result.annotationError ? 'failed' : 'unavailable',
    'Prognostic annotations are unavailable for this completed result.', source);
  const inputRows = (annotations.genes || []).filter((row) => inputs.includes(String(row.gene_symbol).toUpperCase()));
  const evaluable = inputRows.filter((row) => (row.prognosis?.dataset_results || []).some((item) => item.status === 'tested'));
  const threshold = number(request.prognostic_fdr_threshold) ?? 0.1;
  const candidateRows = inputRows.flatMap((row) => (row.prognosis?.dataset_results || [])
    .filter((item) => item.signal && number(item.fdr) !== null && item.fdr <= threshold
      && number(item.hazard_ratio) !== null && item.hazard_ratio > 0)
    .map((item) => ({ ...item, gene: row.gene_symbol, overall_status: row.prognosis.status })));
  const discordant = inputRows.find((row) => row.prognosis?.status === 'discordant');
  const methodNote = 'Exploratory median-split screening without clinical-covariate adjustment; FDR is calculated across this annotation request.';
  const scopeNote = `Annotation filters — TP53: ${filterText(request.mutation_filters)}; stage: ${filterText(request.stage_filters)}.`;
  if (discordant) return finding('prognosis', 'Prognosis', 'mixed',
    `${discordant.gene_symbol} has conflicting prognostic directions across the tested cohorts.`, source,
    [methodNote, scopeNote, 'No single favorable or unfavorable direction is assigned.'], discordant, 85);
  if (!candidateRows.length) return finding('prognosis', 'Prognosis', evaluable.length ? 'no_support' : 'unavailable',
    evaluable.length ? `No supported prognostic association was found among the ${evaluable.length} evaluated input targets.`
      : 'No input target has an evaluable prognostic annotation in this context.', source,
    [`${evaluable.length}/${inputs.length} inputs evaluated; required FDR ≤ ${sig(threshold)} and an estimable hazard ratio.`, methodNote, scopeNote]);
  candidateRows.sort((a, b) => a.fdr - b.fdr);
  const row = candidateRows[0];
  const measure = request.target_modality === 'protein_expression' ? 'protein abundance' : 'expression';
  const directions = new Set(candidateRows.map((item) => item.hazard_ratio > 1 ? 'worse' : 'better'));
  const ci = row.hazard_ratio_ci || [];
  return finding('prognosis', 'Prognosis', 'exploratory',
    `Higher ${row.gene} ${measure} is associated with ${row.hazard_ratio > 1 ? 'shorter' : 'longer'} ${request.survival_endpoint || 'survival'} in ${row.dataset}.`
      + (directions.size > 1 ? ' Other input targets show the opposite direction.' : ''), source,
    [`HR=${fmt(row.hazard_ratio)} (95% CI ${fmt(ci[0])}–${fmt(ci[1])}); FDR=${sig(row.fdr)}; n=${row.sample_count ?? 'NA'}.`,
      `${unique(candidateRows.map((item) => item.gene)).length}/${inputs.length} inputs have an exploratory signal.`, methodNote, scopeNote], row, 85);
}

function fdaEvidence(result, drug, verifiedNames = []) {
  const annotations = result.evidenceAnnotationError ? null : result.evidenceAnnotations;
  const entry = (annotations?.drugs || []).find((row) => drugKey(row.query_name) === drugKey(drug));
  const verified = entry?.fda_status === 'verified_approved'
    || (annotations && verifiedNames.some((name) => drugKey(name) === drugKey(drug)));
  const snapshot = entry?.snapshot_date || annotations?.sources?.fda?.snapshot_date;
  return verified
    ? `Drugs@FDA name match verified${snapshot ? ` (snapshot ${snapshot})` : ''}; breast-cancer indication or suitability for these patients is not established here.`
    : 'FDA status is unverified or unavailable; this does not establish non-approval.';
}

function drugFinding(result, inputs) {
  const payload = result.geneSet;
  const annotations = result.evidenceAnnotationError ? null : result.evidenceAnnotations;
  if (payload) {
    const block = payload.multi_target_drugs;
    const rows = (block?.results || []).filter((row) => row.target_gene_count >= (block.minimum_target_gene_count ?? 2))
      .sort((a, b) => b.target_gene_count - a.target_gene_count || a.drug_name.localeCompare(b.drug_name));
    if (!rows.length) return finding('drug-targets', 'Drug interaction annotations', block ? 'no_support' : 'unavailable',
      block ? 'No returned drug has interaction annotations covering the required number of inputs.' : 'Drug interaction annotations are unavailable.',
      block?.source || 'DGIdb / PRISM');
    const row = rows[0];
    return finding('drug-targets', 'Drug interaction annotations', 'annotated',
      `${row.drug_name} has interaction or target annotations for ${row.target_gene_count}/${inputs.length} inputs (${shortList(row.matched_genes || [])}).`,
      (row.sources || []).join(' · ') || block.source,
      [fdaEvidence(result, row.drug_name), 'Drug–gene annotations do not establish treatment response; interaction types should be checked.'], row, 80);
  }
  const matches = (annotations?.genes || []).filter((row) => inputs.includes(String(row.gene_symbol).toUpperCase()) && row.drug_relevance?.has_interaction);
  if (matches.length) {
    const row = matches[0];
    const relevance = row.drug_relevance;
    const drug = (relevance.fda_verified_drugs || [])[0] || (relevance.matched_drugs || [])[0];
    if (drug) return finding('drug-targets', 'Drug interaction annotations', 'annotated',
      `${row.gene_symbol} has a recorded drug–gene interaction with ${drug}.`,
      (annotations.sources?.drug_gene || ['DGIdb / PRISM']).join(' · '),
      [fdaEvidence(result, drug, relevance.fda_verified_drugs), 'Review the interaction type; an annotation alone does not demonstrate direct binding or treatment benefit.'], row, 60);
  }
  return finding('drug-targets', 'Drug interaction annotations', annotations ? 'no_support' : 'unavailable',
    annotations ? 'No drug interaction annotation was returned for the input target.' : 'Drug interaction annotations are unavailable.', 'DGIdb / PRISM');
}

function sensitivityFinding(result, filters) {
  const payload = result.geneSet;
  const request = payload?.request || result.correlation?.request || {};
  const source = `CCLE · ${request.ccle_subtype || 'All'}`;
  if (payload) {
    const block = payload.shared_drug_sensitivity;
    if (!block?.available) return finding('sensitivity', 'Drug sensitivity associations', 'unavailable',
      block?.unavailable_reason || 'CCLE sensitivity analysis is unavailable.', source);
    const rows = (block.results || []).filter((row) => row.sensitive_gene_count >= block.minimum_gene_count)
      .sort((a, b) => (b.fdr_supported_gene_count ?? 0) - (a.fdr_supported_gene_count ?? 0)
        || b.sensitive_gene_count - a.sensitive_gene_count);
    if (!rows.length) return finding('sensitivity', 'Drug sensitivity associations', 'no_support',
      'No returned drug meets the shared lower-AUC association criteria.', source,
      [`rho ≤ ${fmt(block.sensitivity_threshold)} for at least ${block.minimum_gene_count} inputs.`]);
    const row = rows[0];
    return finding('sensitivity', 'Drug sensitivity associations', 'exploratory',
      `Higher expression of ${row.sensitive_gene_count} inputs is associated with lower ${row.drug_name} AUC in cell lines.`, source,
      [`Matched inputs: ${(row.matched_genes || []).join(', ')}; median rho=${fmt(row.median_rho)}.`,
        `${row.fdr_supported_gene_count ?? 0}/${row.sensitive_gene_count} associations meet FDR ≤ 0.10; paired sample counts are in the drug evidence.`,
        fdaEvidence(result, row.drug_name), 'Cell-line associations do not establish patient response or direct targeting.'], row, 70);
  }
  const block = result.correlation?.result?.gene_drug;
  const count = result.correlation?.cohort_definition?.ccle_sample_count;
  if (request.target_modality === 'protein_expression' || !block || !count) return finding('sensitivity', 'Drug sensitivity associations', 'unavailable',
    'CCLE sensitivity is unavailable for this molecular profile or cohort.', source);
  const threshold = Math.min(number(filters.fdrFilter) ?? 0.05, 0.05);
  const rows = responseRows(block).filter((row) => passesDisplayFilters(row, filters)
    && number(row.r) !== null && row.r <= -0.3 && number(row.fdr) !== null && row.fdr <= threshold
    && !row.outlier_driven && !row.support_note).sort((a, b) => a.fdr - b.fdr || a.r - b.r);
  if (!rows.length) return finding('sensitivity', 'Drug sensitivity associations', 'no_support',
    'No returned lower-AUC association meets the summary criteria under the current display filters.', source,
    [`r ≤ −0.30; FDR ≤ ${sig(threshold)}; sparse or outlier-driven rows excluded.`]);
  const row = rows[0];
  return finding('sensitivity', 'Drug sensitivity associations', 'supported',
    `Higher target expression is associated with lower ${row.name} AUC in cell lines.`, source,
    [`${request.correlation_method || 'Correlation'} r=${fmt(row.r)}; FDR=${sig(row.fdr)}; paired n=${row.n ?? 'NA'}.`,
      fdaEvidence(result, row.name), 'Cell-line associations do not establish patient response or direct targeting.'], row, 70);
}

function filterText(filters) {
  return Object.entries(filters || {}).map(([key, value]) => `${key}: ${Array.isArray(value) ? value.join(', ') : value}`).join('; ') || 'None';
}

export function buildResultSummary(result, filters = {}) {
  if (!result || result.error) return null;
  const payload = result.geneSet;
  const request = payload?.request || result.correlation?.request || {};
  const cohort = payload?.cohort_definition || result.correlation?.cohort_definition || {};
  const inputs = symbols(payload?.target_resolution?.resolved_items || request.target_items || result.targetItems || [result.gene]);
  const requested = symbols(payload?.target_resolution?.requested_items || request.target_items || result.targetItems || inputs);
  const datasets = payload ? [cohort.dataset].filter(Boolean) : cohort.contributing_patient_datasets || request.datasets || [];
  const patientSource = `${datasets.join(' + ') || 'Patient data'} · ${cohort.patient_subtype || cohort.subtype || request.subtype || 'All'}`;
  const cards = [
    payload ? enrichmentFinding(payload, patientSource) : correlationFinding(result, filters, 'pathways', inputs, patientSource),
    payload ? setSimilarityFinding(payload, patientSource) : correlationFinding(result, filters, 'correlations', inputs, patientSource),
    prognosisFinding(result, inputs),
    drugFinding(result, inputs),
    sensitivityFinding(result, filters),
  ];
  const findings = cards.filter((item) => item.priority > 0).sort((a, b) => b.priority - a.priority);
  const sharedTFFindings = payload ? ['upstream', 'downstream'].map((direction) => sharedTFFinding(payload, direction)) : [];
  const warnings = unique([
    ...(payload?.warnings || []), ...(result.correlation?.warnings || []),
    ...(payload?.shared_tf_evidence?.warnings || []),
    ...(result.evidenceAnnotations?.warnings || []), result.annotationError, result.evidenceAnnotationError,
    result.relationshipError, result.stageError, result.survivalError, result.targetExpressionOverviewError,
  ]);
  const missing = payload?.target_resolution?.missing_items || [];
  const unusable = payload?.target_resolution?.unusable_items || [];
  if (missing.length) warnings.unshift(`Not measured in this matrix: ${missing.join(', ')}.`);
  if (unusable.length) warnings.unshift(`Excluded because profiles were not evaluable: ${unusable.join(', ')}.`);
  const headline = findings.length ? findings[0].text : sharedTFFindings.find((item) => item.status === 'binding')?.text
    || 'No supported finding can be highlighted from the returned evidence under these criteria.';
  return {
    version: '1.2',
    mode: payload ? 'multiple' : 'single',
    headline,
    context: {
      inputs, requested, patient: patientSource,
      sampleCount: cohort.sample_count ?? cohort.patient_sample_count ?? null,
      modality: request.target_modality === 'protein_expression' ? 'Protein abundance' : 'Gene expression',
      mutationFilters: filterText(request.mutation_filters), stageFilters: filterText(request.stage_filters),
      ccle: request.ccle_subtype || cohort.ccle_subtype || 'All',
      completedAt: result.completedAt || null,
      displayFdr: payload ? null : filters.fdrFilter || 'all',
      displaySupport: payload ? null : filters.supportFilter || 'all',
      sharedTFQueries: payload ? symbols(payload.shared_tf_evidence?.query_genes || requested) : [],
    },
    highlights: findings.slice(0, 3),
    additionalFindings: findings.slice(3),
    sharedTFFindings,
    unavailable: cards.filter((item) => item.priority === 0),
    warnings: unique(warnings),
    method: 'Selected from returned results; top-result limits apply. Each finding retains its own evidence and thresholds. No new statistical analysis is performed.',
  };
}
