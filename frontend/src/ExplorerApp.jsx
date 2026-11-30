import { createContext, startTransition, useContext, useDeferredValue, useEffect, useMemo, useRef, useState } from 'react';
import './ExplorerApp.css';
import ResultSummary from './ResultSummary.jsx';
import WarningNotice from './WarningNotice.jsx';
import InfoNotice from './InfoNotice.jsx';
import { InfoField, InfoHeading, InfoScope } from './InformationLayout.jsx';
import { cellAnalysisScope, completedSubtype, patientAnalysisScope, REFERENCE_SCOPE } from './analysisScope.js';
import { BROWSE_MODALITIES, BROWSE_SOURCES, browsePayloadMatches, browseSearchContext, normalizeBrowseState } from './browseSources.js';
import { buildResultSummary } from './resultSummary.js';
import { singleTargetSurvivalHref, survivalRowInterpretation } from './survivalResults.js';
import { revealEvidence, setResultPanelsOpen } from './resultDisclosure.js';
import SourceInteractionNetwork from './SourceInteractionNetwork.jsx';

const CollapsibleResultsContext = createContext(false);
const AnalysisScopeContext = createContext(null);

const API_BASE = import.meta.env.VITE_API_BASE_URL || import.meta.env.BASE_URL.replace(/\/$/, '');
const PLATFORM_NAME = 'Breast Cancer Atlas';
const HISTORY_KEY = 'breast-cancer-platform:explorer-history';
const MAX_HISTORY = 6;
const PAGE_SIZE_OPTIONS = [25, 50, 100];
const MAX_HEATMAP_ROWS = 40;
const CORRELATION_EVIDENCE_GENE_LIMIT = 12;
const BACKEND_READY_POLL_MS = 2000;
const TRANSIENT_POST_RETRY_DELAYS_MS = [1000, 2000, 4000, 5000];
const DEFAULT_SUBTYPES = ['All', 'LumA', 'LumB', 'HER2', 'Basal-like', 'Normal', 'Unassigned/Unknown'];
const SUBTYPE_COLORS = {
  LumA: '#2b7c8f',
  LumB: '#6f4aa0',
  HER2: '#c24135',
  'Basal-like': '#c86b38',
  Normal: '#2c9b78',
  'Unassigned/Unknown': '#64748b',
};
const TARGET_MODALITIES = {
  gene_expression: 'Gene',
  protein_expression: 'Protein',
};
const DATASET_OPTIONS = [
  { value: 'TCGA', label: 'TCGA', datasets: ['TCGA'], modalities: ['gene_expression', 'protein_expression'] },
  { value: 'METABRIC', label: 'METABRIC', datasets: ['METABRIC'], modalities: ['gene_expression'] },
];
const APP_TABS = [
  { key: 'browse', label: 'Browse' },
  { key: 'search-single', label: 'Search by single target' },
  { key: 'search-multi', label: 'Search by multiple targets' },
  { key: 'guide', label: 'Guide' },
];
const DEFAULT_STATE = {
  geneQuery: 'PIK3CA',
  multiGeneQuery: 'ESR1, PGR, FOXA1',
  targetModality: 'gene_expression',
  datasets: ['TCGA'],
  subtype: 'All',
  phenotypeSubtype: 'All',
  ccleSubtype: 'All',
  method: 'pearson',
  survivalEndpoint: 'OS',
  stageFeature: 'overall_stage',
  stageFilters: {},
  mutationFilters: {},
  fdrFilter: 'all',
  supportFilter: 'all',
  evidence: {
    genes: true,
    pathways: true,
    drugs: true,
    cytokines: true,
    dependency: true,
    interactions: true,
    tf: true,
    annotations: true,
  },
};

function buildUrl(path) {
  return `${API_BASE}${path}`;
}

function normalizeSubtype(value) {
  if (value === 'TNBC') return 'Basal-like';
  return value || 'All';
}

function shortSubtypeLabel(value) {
  const labels = {
    'Basal-like': 'Basal',
    'Unassigned/Unknown': 'Unassigned',
  };
  return labels[value] || value;
}

function hasFiniteMetric(value) {
  return value !== null && value !== undefined && value !== '' && Number.isFinite(Number(value));
}

function splitTargets(query) {
  return [...new Set(query
    .split(/[\n,;]+/)
    .map((item) => item.trim().toUpperCase())
    .filter(Boolean))];
}

function normalizeDatasetsForModality(datasets, targetModality) {
  const normalized = (datasets || []).filter((dataset) => ['TCGA', 'METABRIC'].includes(dataset));
  if (targetModality === 'protein_expression') return ['TCGA'];
  return [normalized[0] || 'TCGA'];
}

function datasetSelectionValue(datasets) {
  if (datasets.includes('METABRIC')) return 'METABRIC';
  return 'TCGA';
}

function datasetsFromSelection(value) {
  return DATASET_OPTIONS.find((option) => option.value === value)?.datasets || ['TCGA'];
}

function readInitialState() {
  if (typeof window === 'undefined') return DEFAULT_STATE;
  const params = new URLSearchParams(window.location.search);
  const explicitTab = params.get('tab');
  const targetParam = params.get('target') || '';
  const targetParamIsMulti = explicitTab === 'search-multi' || splitTargets(targetParam).length > 1;
  const datasets = (params.get('datasets') || '')
    .split(',')
    .map((item) => item.trim())
    .filter((item) => ['TCGA', 'METABRIC'].includes(item));
  let mutationFilters = {};
  try {
    mutationFilters = params.get('mutation_filters') ? JSON.parse(params.get('mutation_filters')) : {};
  } catch {
    mutationFilters = {};
  }
  let stageFilters = {};
  try {
    stageFilters = params.get('stage_filters') ? JSON.parse(params.get('stage_filters')) : {};
  } catch {
    stageFilters = {};
  }
  const targetModality = TARGET_MODALITIES[params.get('target_modality')] ? params.get('target_modality') : DEFAULT_STATE.targetModality;
  const selectedDatasets = normalizeDatasetsForModality(datasets.length ? datasets : DEFAULT_STATE.datasets, targetModality);
  const patientSubtype = normalizeSubtype(params.get('subtype'));
  const legacyCcleSubtype = params.get('apply_ccle_subtype') === 'false' ? 'All' : patientSubtype;
  return {
    ...DEFAULT_STATE,
    geneQuery: targetParam && !targetParamIsMulti ? targetParam : DEFAULT_STATE.geneQuery,
    multiGeneQuery: targetParam && targetParamIsMulti ? targetParam : DEFAULT_STATE.multiGeneQuery,
    targetModality,
    datasets: selectedDatasets,
    subtype: patientSubtype,
    phenotypeSubtype: normalizeSubtype(params.get('phenotype_subtype') || patientSubtype),
    ccleSubtype: normalizeSubtype(params.get('ccle_subtype') || legacyCcleSubtype),
    method: params.get('method') || DEFAULT_STATE.method,
    survivalEndpoint: params.get('survival_endpoint') || DEFAULT_STATE.survivalEndpoint,
    stageFeature: params.get('stage_feature') || DEFAULT_STATE.stageFeature,
    stageFilters,
    mutationFilters,
  };
}

function readInitialPage() {
  if (typeof window === 'undefined') return 'browse';
  const params = new URLSearchParams(window.location.search);
  const explicitTab = params.get('tab');
  if (explicitTab === 'search') {
    return splitTargets(params.get('target') || '').length > 1 ? 'search-multi' : 'search-single';
  }
  if (APP_TABS.some((tab) => tab.key === explicitTab)) return explicitTab;
  if (params.get('target')) {
    return splitTargets(params.get('target')).length > 1 ? 'search-multi' : 'search-single';
  }
  return 'browse';
}

function readHistory() {
  if (typeof window === 'undefined') return [];
  try {
    const raw = window.localStorage.getItem(HISTORY_KEY);
    const parsed = raw ? JSON.parse(raw) : [];
    return Array.isArray(parsed) ? parsed : [];
  } catch {
    return [];
  }
}

function writeHistory(items) {
  if (typeof window === 'undefined') return;
  window.localStorage.setItem(HISTORY_KEY, JSON.stringify(items));
}

async function apiGet(path) {
  const response = await fetch(buildUrl(path));
  if (!response.ok) throw new Error(`GET ${path} failed`);
  return response.json();
}

async function apiPost(path, payload) {
  return apiPostAttempt(path, payload, 0);
}

function waitMilliseconds(milliseconds) {
  return new Promise((resolve) => window.setTimeout(resolve, milliseconds));
}

async function apiPostAttempt(path, payload, attempt) {
  let response;
  try {
    response = await fetch(buildUrl(path), {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(payload),
    });
  } catch {
    if (attempt < TRANSIENT_POST_RETRY_DELAYS_MS.length) {
      await waitMilliseconds(TRANSIENT_POST_RETRY_DELAYS_MS[attempt]);
      return apiPostAttempt(path, payload, attempt + 1);
    }
    throw new Error('Analysis service is unavailable or still starting. Please try again in a moment.');
  }
  if (!response.ok) {
    let message = `${path} failed`;
    let hasApiDetail = false;
    try {
      const detail = await response.json();
      if (detail.detail) {
        message = detail.detail;
        hasApiDetail = true;
      }
    } catch {
      // Keep the generic message for non-JSON responses.
    }
    const isTransientProxyFailure = [502, 503, 504].includes(response.status)
      || (response.status === 500 && !hasApiDetail);
    if (isTransientProxyFailure && attempt < TRANSIENT_POST_RETRY_DELAYS_MS.length) {
      await waitMilliseconds(TRANSIENT_POST_RETRY_DELAYS_MS[attempt]);
      return apiPostAttempt(path, payload, attempt + 1);
    }
    if (isTransientProxyFailure) {
      message = 'Analysis service is unavailable or still starting. Please try again in a moment.';
    }
    throw new Error(message);
  }
  return response.json();
}

function niceR(value) {
  if (value === null || value === undefined || Number.isNaN(value)) return 'NA';
  return Number(value).toFixed(3);
}

function niceP(value) {
  if (value === null || value === undefined || Number.isNaN(value)) return 'NA';
  if (value === 0) return '<1e-300';
  return value < 0.001 ? value.toExponential(2) : value.toFixed(3);
}

function niceCount(value) {
  if (value === null || value === undefined || Number.isNaN(value)) return 'NA';
  return Number(value).toLocaleString();
}

function targetScoreAxisLabel(targetScoring) {
  const labels = {
    gene_expression: 'Gene expression score',
    protein_expression: 'Protein abundance score',
    mean_protein_expression_signature: 'Mean protein abundance score',
    ssgsea_like_signature: 'Signature score (ssGSEA-like)',
  };
  return labels[targetScoring] || 'Target score';
}

function survivalEndpointLabel(endpoint) {
  const labels = {
    OS: 'Overall survival',
    DFS: 'Disease-free survival',
    DSS: 'Disease-specific survival',
    PFS: 'Progression-free survival',
  };
  return labels[endpoint] || `${endpoint || 'Survival'} survival`;
}

function formatCountMap(counts = {}) {
  const entries = Object.entries(counts);
  if (!entries.length) return 'NA';
  return entries.map(([key, value]) => `${key} ${value}`).join(' / ');
}

function nicePercent(value) {
  if (value === null || value === undefined || Number.isNaN(value)) return 'NA';
  return `${(Number(value) * 100).toFixed(0)}%`;
}

function isSearchPage(page) {
  return page === 'search-single' || page === 'search-multi';
}

function queryTextForPage(state, page) {
  return page === 'search-multi' ? state.multiGeneQuery : state.geneQuery;
}

function formatQuery(state, page = 'search-single') {
  const targets = splitTargets(queryTextForPage(state, page));
  const visibleTargets = targets.slice(0, 4);
  const hiddenTargetCount = Math.max(0, targets.length - visibleTargets.length);
  const targetLabel = page === 'search-multi'
    ? `${niceCount(targets.length)}-feature set · ${visibleTargets.join(' + ')}${hiddenTargetCount ? ` +${niceCount(hiddenTargetCount)} more` : ''}`
    : targets[0] || 'Untitled';
  const phenotypeContext = page === 'search-single' && state.phenotypeSubtype && state.phenotypeSubtype !== state.subtype
    ? ` · Phenotype ${state.phenotypeSubtype}`
    : '';
  return `${targetLabel} · ${TARGET_MODALITIES[state.targetModality] || 'Gene expression'} · ${state.datasets.join('+')} · Patient ${state.subtype} · CCLE ${state.ccleSubtype}${phenotypeContext}`;
}

function buildShareSearch(state, page = 'search-single') {
  const params = new URLSearchParams();
  params.set('tab', page);
  params.set('target', queryTextForPage(state, page));
  params.set('target_modality', state.targetModality);
  params.set('datasets', state.datasets.join(','));
  params.set('subtype', state.subtype);
  params.set('phenotype_subtype', state.phenotypeSubtype);
  params.set('ccle_subtype', state.ccleSubtype);
  params.set('method', state.method);
  params.set('survival_endpoint', state.survivalEndpoint);
  params.set('stage_feature', state.stageFeature);
  if (Object.keys(state.stageFilters || {}).length) {
    params.set('stage_filters', JSON.stringify(state.stageFilters));
  }
  if (Object.keys(state.mutationFilters || {}).length) {
    params.set('mutation_filters', JSON.stringify(state.mutationFilters));
  }
  return params.toString();
}

function relationshipDataset(datasets) {
  return datasets[0] || 'TCGA';
}

function resolveCcleSubtype(request = {}, state = DEFAULT_STATE) {
  if (request.ccle_subtype !== null && request.ccle_subtype !== undefined) {
    return normalizeSubtype(request.ccle_subtype);
  }
  if (request.apply_subtype_to_ccle !== null && request.apply_subtype_to_ccle !== undefined) {
    return request.apply_subtype_to_ccle
      ? normalizeSubtype(request.subtype || state.subtype)
      : 'All';
  }
  return normalizeSubtype(state.ccleSubtype);
}

function encodeCsv(rows) {
  if (!rows.length) return '';
  const headers = Object.keys(rows[0]);
  const lines = rows.map((row) =>
    headers
      .map((header) => {
        const value = row[header];
        if (value === null || value === undefined) return '';
        const text = Array.isArray(value) ? value.join(' | ') : String(value);
        const escaped = text.replaceAll('"', '""');
        return /[",\n]/.test(escaped) ? `"${escaped}"` : escaped;
      })
      .join(','),
  );
  return [headers.join(','), ...lines].join('\n');
}

function downloadText(filename, text, mimeType) {
  const blob = new Blob([`\uFEFF${text}`], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a');
  link.href = url;
  link.download = filename;
  link.click();
  URL.revokeObjectURL(url);
}

function slugify(value) {
  return String(value || 'query')
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '_')
    .replace(/^_+|_+$/g, '')
    .slice(0, 64);
}

function rowMatchesFilters(row, fdrFilter, supportFilter) {
  if (row.is_self_correlation) return true;
  if (fdrFilter !== 'all') {
    const fdr = Number(row.fdr);
    if (!Number.isFinite(fdr) || fdr > Number(fdrFilter)) return false;
  }
  if (supportFilter === 'supported' && (row.support_note || row.outlier_driven)) return false;
  if (supportFilter === 'replicated' && row.consensus_tier && row.consensus_tier !== 'strong') return false;
  return true;
}

function mergeDirections(block, fdrFilter, supportFilter) {
  const rows = [
    ...(block?.top_negative || []).map((row) => ({ ...row, result_side: 'negative' })),
    ...(block?.top_positive || []).map((row) => ({ ...row, result_side: 'positive' })),
  ];
  return rows.filter((row) => rowMatchesFilters(row, fdrFilter, supportFilter));
}

function correlationGeneCandidates(result, fdrFilter, supportFilter) {
  const inputGenes = new Set(
    (result?.correlation?.request?.target_items || [result?.gene])
      .filter(Boolean)
      .map((gene) => String(gene).toUpperCase()),
  );
  const rows = mergeDirections(
    result?.correlation?.result?.gene_gene,
    fdrFilter,
    supportFilter,
  )
    .filter((row) => row.name && !inputGenes.has(String(row.name).toUpperCase()))
    .sort((a, b) => Math.abs(Number(b.r) || 0) - Math.abs(Number(a.r) || 0));
  const seen = new Set();
  return rows
    .filter((row) => {
      const gene = String(row.name).toUpperCase();
      if (seen.has(gene)) return false;
      seen.add(gene);
      return true;
    })
    .slice(0, CORRELATION_EVIDENCE_GENE_LIMIT);
}

function scopedEvidenceItems(result, correlationEvidence, scope) {
  if (scope === 'correlation') return correlationEvidence?.items || [];
  if (result?.inputEvidenceItems?.length) return result.inputEvidenceItems;
  if (!result?.relationships) return [];
  return [{
    gene: result.gene || result.relationships.query_gene,
    correlation: null,
    relationships: result.relationships,
  }];
}

function scopedRelationshipRows(items, relationshipKey) {
  return (items || []).flatMap((item) =>
    (item.relationships?.result?.[relationshipKey] || []).map((row) => ({
      ...row,
      source_gene: item.gene,
      source_gene_r: item.correlation?.r,
      source_gene_fdr: item.correlation?.fdr,
      source_gene_direction: item.correlation?.direction || item.correlation?.result_side,
    })),
  );
}

function EvidenceScopeControl({
  noun,
  value,
  onChange,
  correlationGeneCount,
  inputGeneCount = 1,
}) {
  return (
    <label>
      <span>Gene basis</span>
      <select value={value} onChange={(event) => onChange(event.target.value)}>
        <option value="input">
          {noun} by input {inputGeneCount > 1 ? `genes (${niceCount(inputGeneCount)})` : 'gene'}
        </option>
        <option value="correlation" disabled={!correlationGeneCount}>
          {noun} by correlation genes ({niceCount(correlationGeneCount)})
        </option>
      </select>
    </label>
  );
}

function positiveRows(block, state, threshold = 0.3) {
  return mergeDirections(block, state.fdrFilter, state.supportFilter).filter((row) => Number(row.r) > threshold);
}

function negativeRows(block, state, threshold = -0.3) {
  return mergeDirections(block, state.fdrFilter, state.supportFilter).filter((row) => Number(row.r) < threshold);
}

function rowKey(row, index) {
  return `${row.name || row.gene || row.gene_symbol || row.pathway_name || row.drug_name || index}-${index}`;
}

function normalizeDrugName(value) {
  return String(value || '')
    .replace(/\s*\((?:PRISM|CTRP):[^)]+\)\s*$/i, '')
    .toUpperCase()
    .replace(/[^A-Z0-9]+/g, '');
}

function evidenceGeneAnnotation(result, gene) {
  const normalized = String(gene || '').trim().toUpperCase();
  return (result?.evidenceAnnotations?.genes || []).find(
    (row) => String(row.gene_symbol || '').toUpperCase() === normalized,
  ) || null;
}

function evidenceDrugAnnotation(result, drug) {
  const normalized = normalizeDrugName(drug);
  return (result?.evidenceAnnotations?.drugs || []).find(
    (row) => normalizeDrugName(row.query_name) === normalized,
  ) || null;
}

function prognosisLabel(prognosis) {
  const labels = {
    replicated_signal: 'Replicated signal',
    supported_signal: 'Supported signal',
    single_cohort_signal: 'Single-cohort signal',
    discordant: 'Discordant',
    not_supported: 'No supported signal',
    unavailable: 'Unavailable',
  };
  return labels[prognosis?.status] || 'Unavailable';
}

function PrognosisCell({ result, gene }) {
  const prognosis = evidenceGeneAnnotation(result, gene)?.prognosis;
  const supported = prognosis?.has_exploratory_signal;
  const direction = prognosis?.direction === 'unfavorable_high_expression'
    ? ' · high=worse'
    : prognosis?.direction === 'favorable_high_expression'
      ? ' · high=better'
      : '';
  const detail = (prognosis?.dataset_results || []).map((row) => (
    `${row.dataset}: p=${row.p_value ?? 'NA'}, FDR=${row.fdr ?? 'NA'}, HR=${row.hazard_ratio ?? 'NA'}`
  )).join(' | ');
  return (
    <span title={detail}>
      <Pill tone={supported ? 'good' : prognosis?.status === 'discordant' ? 'warn' : 'muted'}>
        {prognosisLabel(prognosis)}{direction}
      </Pill>
    </span>
  );
}

function DrugRelevanceCell({ result, gene }) {
  const relevance = evidenceGeneAnnotation(result, gene)?.drug_relevance;
  if (!relevance?.has_interaction) return <Pill tone="muted">No annotation</Pill>;
  return (
    <span title={(relevance.matched_drugs || []).join(', ')}>
      {niceCount(relevance.matched_drug_count)} drugs · {relevance.interaction_tier || 'interaction'}
    </span>
  );
}

function GeneFdaDrugCell({ result, gene }) {
  const relevance = evidenceGeneAnnotation(result, gene)?.drug_relevance;
  const drugs = relevance?.fda_verified_drugs || [];
  return drugs.length ? <CompactList items={drugs} /> : 'None verified';
}

function FdaStatusCell({ result, drug }) {
  const annotation = evidenceDrugAnnotation(result, drug);
  if (annotation?.fda_status === 'verified_approved') {
    return (
      <span title={`Drugs@FDA ${annotation.snapshot_date || ''}; applications: ${(annotation.application_numbers || []).join(', ')}`}>
        <Pill tone="good">Verified</Pill>
      </span>
    );
  }
  return (
    <span title={annotation?.note || 'No exact Drugs@FDA match; unknown, not confirmed unapproved.'}>
      <Pill tone="muted">Not verified</Pill>
    </span>
  );
}

function compactDrugChartLabel(value) {
  const label = String(value || '')
    .replace(/\s*\(CTRP:[^)]+\)\s*$/i, '')
    .trim();
  return label.length > 22 ? `${label.slice(0, 20)}…` : label;
}

function correlationColor(value) {
  if (value === null || value === undefined || value === '') return '#f1f5f9';
  const numeric = Number(value);
  if (!Number.isFinite(numeric)) return '#f1f5f9';
  const opacity = 0.18 + Math.min(Math.abs(numeric), 1) * 0.68;
  return numeric < 0 ? `rgba(29, 100, 118, ${opacity})` : `rgba(180, 83, 42, ${opacity})`;
}

const STAGE_CATEGORY_COLORS = ['#cbd5e1', '#a7d8c8', '#a9c9e8', '#f1c27d', '#e7a0aa'];
const FALLBACK_STAGE_COLORS = ['#c4b5fd', '#99d5ca', '#f4b8d1', '#b7d7a8', '#f6d6ad', '#b8c7e0'];

function stageCategoryColor(stage) {
  const compact = String(stage || '').trim().toUpperCase().replace(/[^A-Z0-9]/g, '');
  const numericMatch = compact.match(/^(?:STAGE|T|N|M)?([0-4])(?:[ABC])?$/);
  if (numericMatch) return STAGE_CATEGORY_COLORS[Number(numericMatch[1])];

  const romanMatch = compact.match(/^(?:STAGE)?(IV|III|II|I)(?:[ABC])?$/);
  if (romanMatch) {
    const romanIndex = { I: 1, II: 2, III: 3, IV: 4 }[romanMatch[1]];
    return STAGE_CATEGORY_COLORS[romanIndex];
  }

  let hash = 0;
  for (const character of compact) hash = (hash * 31 + character.charCodeAt(0)) >>> 0;
  return FALLBACK_STAGE_COLORS[hash % FALLBACK_STAGE_COLORS.length];
}

function heatmapCorrelationValue(value) {
  if (value === null || value === undefined || value === '') return null;
  const numeric = Number(value);
  return Number.isFinite(numeric) ? numeric : null;
}

function effectX(value, min, max, left, width) {
  const span = max - min || 1;
  return left + ((Number(value) - min) / span) * width;
}

function ContextIcon({ type }) {
  if (type === 'patient') {
    return (
      <svg className="context-icon" viewBox="0 0 24 24" aria-hidden="true">
        <circle cx="9" cy="7" r="3" />
        <path d="M3.5 18.5c.4-4 2.2-6 5.5-6s5.1 2 5.5 6" />
        <circle cx="17" cy="9" r="2.2" />
        <path d="M15.2 13.7c3.1-.5 5 1.1 5.3 4.3" />
      </svg>
    );
  }
  if (type === 'cell') {
    return (
      <svg className="context-icon" viewBox="0 0 24 24" aria-hidden="true">
        <circle cx="12" cy="12" r="9" />
        <circle cx="11" cy="11" r="3.4" />
        <circle cx="17" cy="8" r="1" />
        <path d="M6.5 15.5c1.4-.9 2.7-.8 4 .3M15 16.5c1-.6 1.8-.6 2.7 0" />
      </svg>
    );
  }
  if (type === 'dataset') {
    return (
      <svg className="context-icon" viewBox="0 0 24 24" aria-hidden="true">
        <ellipse cx="12" cy="5.5" rx="7.5" ry="3" />
        <path d="M4.5 5.5v6c0 1.7 3.4 3 7.5 3s7.5-1.3 7.5-3v-6M4.5 11.5v6c0 1.7 3.4 3 7.5 3s7.5-1.3 7.5-3v-6" />
      </svg>
    );
  }
  return null;
}

function ContextLabel({ type, children }) {
  return (
    <span className="context-label">
      <ContextIcon type={type} />
      <span>{children}</span>
    </span>
  );
}

function statContextType(label) {
  const text = typeof label === 'string' ? label : '';
  if (/CCLE|cell/i.test(text)) return 'cell';
  if (/patient/i.test(text)) return 'patient';
  if (/dataset|cohort/i.test(text)) return 'dataset';
  return null;
}

function Stat({ label, value, contextType }) {
  const iconType = contextType || statContextType(label);
  return (
    <div className="stat">
      <span>{iconType ? <ContextLabel type={iconType}>{label}</ContextLabel> : label}</span>
      <strong>{value}</strong>
    </div>
  );
}

function Pill({ tone = 'neutral', children }) {
  return <span className={`pill pill--${tone}`}>{children}</span>;
}

function ToggleButton({ active, children, onClick }) {
  return (
    <button type="button" className={`toggle-button${active ? ' toggle-button--active' : ''}`} onClick={onClick}>
      {children}
    </button>
  );
}

function Confidence({ confidence }) {
  if (!confidence) return null;
  return <Pill tone={confidence.level === 'high' ? 'good' : confidence.level === 'medium' ? 'warn' : 'muted'}>{confidence.level}</Pill>;
}

function EffectCell({ value }) {
  const numeric = Number(value);
  const width = Number.isFinite(numeric) ? `${Math.max(Math.min(Math.abs(numeric), 1) * 100, 3)}%` : '0%';
  const side = numeric < 0 ? 'negative' : 'positive';
  return (
    <div className="effect-cell">
      <span>{niceR(value)}</span>
      <div className={`effect-track effect-track--${side}`}>
        <div className="effect-bar" style={{ width }} />
      </div>
    </div>
  );
}

function SupportCell({ row }) {
  if (row.is_self_correlation) return <Pill tone="neutral">self</Pill>;
  if (row.outlier_driven) {
    const detail = row.most_influential_sample_id
      ? `Most influential sample ${row.most_influential_sample_id}; Pearson without it=${niceR(row.pearson_without_most_influential)}`
      : 'One sample dominates the Pearson correlation.';
    return <span title={detail}><Pill tone="warn">outlier-driven</Pill></span>;
  }
  if (row.support_note) return <Pill tone="warn">sparse</Pill>;
  if (row.consensus_tier) return <Pill tone={row.consensus_tier === 'strong' ? 'good' : 'muted'}>{row.consensus_tier}</Pill>;
  return <Pill tone="neutral">n={row.n ?? 'NA'}</Pill>;
}

function datasetColor(dataset) {
  const colors = {
    TCGA: '#2b7c8f',
    METABRIC: '#c86b38',
    CCLE: '#6f4aa0',
  };
  return colors[dataset] || '#64748b';
}

function numericExtent(values, padding = 0.08) {
  const finite = values.map(Number).filter(Number.isFinite);
  if (!finite.length) return [0, 1];
  let min = Math.min(...finite);
  let max = Math.max(...finite);
  if (Math.abs(max - min) < 1e-12) {
    min -= 0.5;
    max += 0.5;
  }
  const pad = (max - min) * padding;
  return [min - pad, max + pad];
}

function quantileSorted(values, probability) {
  if (!values.length) return null;
  const position = (values.length - 1) * probability;
  const lower = Math.floor(position);
  const upper = Math.ceil(position);
  if (lower === upper) return values[lower];
  return values[lower] + (values[upper] - values[lower]) * (position - lower);
}

function stablePointJitter(value, radius) {
  const text = String(value || 'point');
  let hash = 0;
  for (let index = 0; index < text.length; index += 1) {
    hash = ((hash << 5) - hash + text.charCodeAt(index)) | 0;
  }
  return (((Math.abs(hash) % 1001) / 1000) * 2 - 1) * radius;
}

function DataTable({ rows, columns, empty = 'No rows match the current filters.' }) {
  return (
    <div className="table-wrap">
      <table>
        <thead>
          <tr>
            {columns.map((column) => (
              <th key={column.key}>{column.label}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {rows.length ? (
            rows.map((row, index) => (
              <tr key={rowKey(row, index)}>
                {columns.map((column) => (
                  <td key={column.key}>{column.render ? column.render(row) : row[column.key]}</td>
                ))}
              </tr>
            ))
          ) : (
            <tr>
              <td className="empty-cell" colSpan={columns.length}>
                {empty}
              </td>
            </tr>
          )}
        </tbody>
      </table>
    </div>
  );
}

function PaginatedDataTable({
  rows,
  columns,
  empty = 'No rows match the current filters.',
  defaultPageSize = 25,
  pageSizeOptions = PAGE_SIZE_OPTIONS,
}) {
  const safeRows = Array.isArray(rows) ? rows : [];
  const [pagination, setPagination] = useState({ page: 0, pageSize: defaultPageSize, rowSignature: '' });
  const pageSize = pagination.pageSize;
  const pageCount = Math.max(1, Math.ceil(safeRows.length / pageSize));
  const rowSignature = `${safeRows.length}:${rowKey(safeRows[0] || {}, 0)}:${rowKey(safeRows[safeRows.length - 1] || {}, safeRows.length - 1)}`;
  const activePage = pagination.rowSignature === rowSignature ? pagination.page : 0;
  const safePage = Math.min(activePage, pageCount - 1);
  const start = safeRows.length ? safePage * pageSize : 0;
  const end = Math.min(start + pageSize, safeRows.length);
  const updatePage = (page) => setPagination({ page, pageSize, rowSignature });
  const updatePageSize = (nextPageSize) => setPagination({ page: 0, pageSize: nextPageSize, rowSignature });

  return (
    <div className="paginated-table">
      <div className="pagination-tools">
        <span className="pagination-status">
          {safeRows.length ? `${niceCount(start + 1)}-${niceCount(end)} of ${niceCount(safeRows.length)}` : '0 rows'}
        </span>
        <label className="pagination-size">
          <span>Rows</span>
          <select value={pageSize} onChange={(event) => updatePageSize(Number(event.target.value))}>
            {pageSizeOptions.map((option) => (
              <option key={option} value={option}>
                {option}
              </option>
            ))}
          </select>
        </label>
        <div className="pagination-buttons" aria-label="Pagination controls">
          <button type="button" onClick={() => updatePage(0)} disabled={safePage === 0}>
            First
          </button>
          <button type="button" onClick={() => updatePage(Math.max(0, safePage - 1))} disabled={safePage === 0}>
            Prev
          </button>
          <span>
            {safeRows.length ? safePage + 1 : 0} / {safeRows.length ? pageCount : 0}
          </span>
          <button
            type="button"
            onClick={() => updatePage(Math.min(pageCount - 1, safePage + 1))}
            disabled={safePage >= pageCount - 1}
          >
            Next
          </button>
          <button type="button" onClick={() => updatePage(pageCount - 1)} disabled={safePage >= pageCount - 1}>
            Last
          </button>
        </div>
      </div>
      <DataTable rows={safeRows.slice(start, end)} columns={columns} empty={empty} />
    </div>
  );
}

function CorrelationScatterPlot({ scatter }) {
  const [viewMode, setViewMode] = useState('full');
  const points = (scatter?.points || []).filter((point) => hasFiniteMetric(point.x) && hasFiniteMetric(point.y));
  if (!points.length) return <div className="empty-visual">No paired values are available for this scatterplot.</div>;
  const diagnostics = scatter?.diagnostics || {};
  const centralView = diagnostics.central_view || {};
  const hasCentralView = [centralView.x_min, centralView.x_max, centralView.y_min, centralView.y_max].every(hasFiniteMetric);
  const centralPoints = hasCentralView
    ? points.filter((point) => (
        Number(point.x) >= Number(centralView.x_min)
        && Number(point.x) <= Number(centralView.x_max)
        && Number(point.y) >= Number(centralView.y_min)
        && Number(point.y) <= Number(centralView.y_max)
      ))
    : points;
  const useCentralView = viewMode === 'central' && hasCentralView && centralPoints.length >= 3;
  const displayedPoints = useCentralView ? centralPoints : points;
  const width = 760;
  const height = 460;
  const left = 70;
  const right = width - 28;
  const top = 30;
  const bottom = height - 74;
  const trend = useCentralView ? centralView.trendline || {} : scatter?.trendline || {};
  const xValues = [
    ...displayedPoints.map((point) => point.x),
    trend.x1,
    trend.x2,
  ].filter(hasFiniteMetric);
  const yValues = [
    ...displayedPoints.map((point) => point.y),
    trend.y1,
    trend.y2,
  ].filter(hasFiniteMetric);
  const [xMin, xMax] = numericExtent(xValues);
  const [yMin, yMax] = numericExtent(yValues);
  const xScale = (value) => left + ((Number(value) - xMin) / (xMax - xMin || 1)) * (right - left);
  const yScale = (value) => bottom - ((Number(value) - yMin) / (yMax - yMin || 1)) * (bottom - top);
  const xTicks = [xMin, (xMin + xMax) / 2, xMax];
  const yTicks = [yMin, (yMin + yMax) / 2, yMax];
  const datasets = [...new Set(points.map((point) => point.dataset))].sort();
  const canDrawTrend = [trend.x1, trend.y1, trend.x2, trend.y2].every(hasFiniteMetric);
  return (
    <div className="scatter-plot-shell">
      <div className="scatter-toolbar">
        <div className="scatter-view-toggle" role="group" aria-label="Scatterplot range">
          <button type="button" className={viewMode === 'full' ? 'active' : ''} onClick={() => setViewMode('full')}>
            Full range
          </button>
          <button type="button" className={viewMode === 'central' ? 'active' : ''} disabled={!hasCentralView} onClick={() => setViewMode('central')}>
            Central 99%
          </button>
        </div>
        <span>
          {niceCount(displayedPoints.length)} / {niceCount(points.length)} points shown
          {useCentralView && points.length > displayedPoints.length ? ` · ${niceCount(points.length - displayedPoints.length)} outside view` : ''}
        </span>
      </div>
      <InfoNotice label="About this analysis">Range controls change the display only; reported correlations retain all paired samples.</InfoNotice>
      <svg className="chart-svg scatter-svg" width={width} height={height} role="img" aria-label={`${scatter.feature_name} correlation scatterplot`}>
        <rect x={left} y={top} width={right - left} height={bottom - top} className="scatter-plot-bg" />
        {xTicks.map((tick) => {
          const x = xScale(tick);
          return (
            <g key={`x-${tick}`}>
              <line className="chart-grid-line" x1={x} x2={x} y1={top} y2={bottom} />
              <text className="chart-axis-text" x={x} y={bottom + 22} textAnchor="middle">
                {niceR(tick)}
              </text>
            </g>
          );
        })}
        {yTicks.map((tick) => {
          const y = yScale(tick);
          return (
            <g key={`y-${tick}`}>
              <line className="chart-grid-line" x1={left} x2={right} y1={y} y2={y} />
              <text className="chart-axis-text" x={left - 12} y={y + 4} textAnchor="end">
                {niceR(tick)}
              </text>
            </g>
          );
        })}
        <line className="axis-line" x1={left} x2={right} y1={bottom} y2={bottom} />
        <line className="axis-line" x1={left} x2={left} y1={top} y2={bottom} />
        {displayedPoints.map((point, index) => (
          <circle
            key={`${point.sample_id || point.dataset}-${index}`}
            cx={xScale(point.x)}
            cy={yScale(point.y)}
            r={point.is_most_influential ? 5.2 : 3.2}
            fill={datasetColor(point.dataset)}
            className={`scatter-point${point.is_most_influential ? ' scatter-point--influential' : ''}`}
          >
            <title>{`${point.sample_id || 'Unknown sample'} · ${point.dataset} · ${point.subtype || 'NA'}${point.stage ? ` · ${point.stage}` : ''} · x=${niceR(point.x)} · y=${niceR(point.y)}${point.is_most_influential ? ' · most influential for Pearson r' : ''}`}</title>
          </circle>
        ))}
        {canDrawTrend ? (
          <line
            className="scatter-trend-line"
            x1={xScale(trend.x1)}
            y1={yScale(trend.y1)}
            x2={xScale(trend.x2)}
            y2={yScale(trend.y2)}
          />
        ) : null}
        <text className="chart-axis-label" x={(left + right) / 2} y={height - 24} textAnchor="middle">
          {scatter.x_label || 'Target score'}
        </text>
        <text className="chart-axis-label" transform={`rotate(-90 18 ${(top + bottom) / 2})`} x="18" y={(top + bottom) / 2} textAnchor="middle">
          {scatter.y_label || scatter.feature_name}
        </text>
      </svg>
      <div className="scatter-legend">
        {datasets.map((dataset) => (
          <span key={dataset}>
            <i style={{ background: datasetColor(dataset) }} />
            {dataset}
          </span>
        ))}
        {diagnostics.outlier_driven ? (
          <span>
            <i className="scatter-influence-key" />
            Most influential Pearson point
          </span>
        ) : null}
      </div>
    </div>
  );
}

function CorrelationScatterModal({ scatterState, onClose }) {
  const { row, payload, loading, error } = scatterState;
  if (!row) return null;
  const targetLabel = payload?.target_resolution?.resolved_items?.join(' + ') || 'Query target';
  const diagnostics = payload?.diagnostics;
  const influentialPoint = (payload?.points || []).find((point) => point.is_most_influential);
  return (
    <div className="modal-backdrop" role="presentation" onMouseDown={onClose}>
      <div className="modal-panel scatter-modal" role="dialog" aria-modal="true" aria-label={`${row.name} scatterplot`} onMouseDown={(event) => event.stopPropagation()}>
        <div className="modal-head">
          <div>
            <span className="eyebrow">Correlation Scatter</span>
            <h2>{targetLabel} vs {row.name}</h2>
          </div>
          <button type="button" className="icon-text-button" onClick={onClose}>Close</button>
        </div>
        {loading ? <div className="empty-visual">Loading paired patient values...</div> : null}
        {error ? <div className="alert alert--error">{error}</div> : null}
        {payload && !loading ? (
          <>
            <div className="mini-stat-grid">
              <Stat label="r" value={niceR(payload.r)} />
              <Stat label="n" value={niceCount(payload.n)} />
              <Stat label="Method" value={payload.method?.correlation || 'NA'} />
              <Stat label="Feature" value={payload.feature_entity_type || 'gene'} />
            </div>
            {diagnostics ? (
              <div className={`scatter-diagnostics${diagnostics.outlier_driven ? ' scatter-diagnostics--warning' : ''}`}>
                <div className="scatter-diagnostics__header">
                  <div>
                    <span className="eyebrow">Robustness check</span>
                    <h3>Pearson influence diagnostics</h3>
                  </div>
                  <Pill tone={diagnostics.outlier_driven ? 'warn' : 'good'}>
                    {diagnostics.outlier_driven ? 'outlier-driven' : 'no dominant point'}
                  </Pill>
                </div>
                <div className="mini-stat-grid">
                  <Stat label="Pearson r" value={niceR(diagnostics.pearson_r)} />
                  <Stat label="Spearman ρ" value={niceR(diagnostics.spearman_r)} />
                  <Stat label="Max leave-one-out Δr" value={niceR(diagnostics.max_leave_one_out_delta)} />
                  <Stat label="Pearson without point" value={niceR(diagnostics.pearson_without_most_influential)} />
                </div>
                {diagnostics.most_influential_sample_id ? (
                  <p>
                    Most influential sample: <strong>{diagnostics.most_influential_sample_id}</strong>
                    {influentialPoint ? ` · x=${niceR(influentialPoint.x)} · y=${niceR(influentialPoint.y)}` : ''}
                  </p>
                ) : null}
              </div>
            ) : null}
            {(payload.warnings || []).length ? (
              <WarningNotice label="Scatter plot warnings">
                {payload.warnings.map((warning) => (
                  <p key={warning}>{warning}</p>
                ))}
              </WarningNotice>
            ) : null}
            <CorrelationScatterPlot key={`${payload.feature_name}-${payload.method?.correlation || ''}`} scatter={payload} />
          </>
        ) : null}
      </div>
    </div>
  );
}

function isBreastCancerDrug(row, drugName) {
  if (row.breast_cancer_drug) return true;
  const normalizedDrug = normalizeDrugName(drugName);
  return (row.breast_cancer_drugs || []).some((drug) => normalizeDrugName(drug) === normalizedDrug);
}

function DrugName({ row, name }) {
  const isHighlighted = isBreastCancerDrug(row, name);
  return <span className={`drug-name${isHighlighted ? ' drug-name--breast-cancer' : ''}`}>{name || 'NA'}</span>;
}

function DrugNameList({ row, limit = 6 }) {
  const breastCancerDrugs = row.breast_cancer_drugs || [];
  const breastCancerSet = new Set(breastCancerDrugs.map(normalizeDrugName));
  const ordered = [
    ...breastCancerDrugs,
    ...(row.drugs || []).filter((drug) => !breastCancerSet.has(normalizeDrugName(drug))),
  ].filter(Boolean);
  if (!ordered.length) return 'NA';
  const visible = ordered.slice(0, limit);
  const hiddenCount = Math.max(0, ordered.length - visible.length);
  return (
    <span>
      {visible.map((drug, index) => {
        const isBreastCancerDrug = breastCancerSet.has(normalizeDrugName(drug));
        return (
          <span key={`${drug}-${index}`}>
            {index ? ', ' : ''}
            <span className={`drug-name${isBreastCancerDrug ? ' drug-name--breast-cancer' : ''}`}>{drug}</span>
          </span>
        );
      })}
      {hiddenCount ? <span className="drug-list-more"> +{hiddenCount}</span> : null}
    </span>
  );
}

function ScopeLabels({ scope }) {
  if (!scope) return null;
  return <div className="analysis-scope" aria-label="Evidence scope">{[...new Set([scope].flat().filter(Boolean))].map((label) => <span key={label}>{label}</span>)}</div>;
}

function Section({ scope, ...props }) {
  const inheritedScope = useContext(AnalysisScopeContext);
  const effectiveScope = scope ?? inheritedScope;
  return <AnalysisScopeContext.Provider value={effectiveScope}><InfoScope><SectionContent {...props} scope={effectiveScope} /></InfoScope></AnalysisScopeContext.Provider>;
}

function SectionContent({ id, title, eyebrow, confidence, action, children, scope }) {
  const collapsible = useContext(CollapsibleResultsContext);
  if (collapsible) {
    return (
      <details id={id} tabIndex={id ? -1 : undefined} className="result-section result-disclosure" data-result-panel>
        <summary className="section-head result-disclosure__summary">
          <div><span className="eyebrow">{eyebrow}</span><InfoHeading><h2>{title}</h2></InfoHeading><ScopeLabels scope={scope} /></div>
          <div className="section-tools"><Confidence confidence={confidence} /><DisclosureIndicator /></div>
        </summary>
        <div className="result-disclosure__body">
          {action ? <div className="section-tools result-disclosure__actions">{action}</div> : null}
          {children}
        </div>
      </details>
    );
  }
  return (
    <section id={id} tabIndex={id ? -1 : undefined} className="result-section">
      <div className="section-head">
        <div>
          <span className="eyebrow">{eyebrow}</span>
          <InfoHeading><h2>{title}</h2></InfoHeading>
          <ScopeLabels scope={scope} />
        </div>
        <div className="section-tools">
          <Confidence confidence={confidence} />
          {action}
        </div>
      </div>
      {children}
    </section>
  );
}

function WorkspaceBlock({ scope, ...props }) {
  const inheritedScope = useContext(AnalysisScopeContext);
  const effectiveScope = scope ?? inheritedScope;
  return <AnalysisScopeContext.Provider value={effectiveScope}><InfoScope><WorkspaceBlockContent {...props} scope={effectiveScope} /></InfoScope></AnalysisScopeContext.Provider>;
}

function WorkspaceBlockContent({ id, title, eyebrow, children, scope }) {
  const collapsible = useContext(CollapsibleResultsContext);
  if (collapsible) {
    return (
      <details id={id} tabIndex={id ? -1 : undefined} className="workspace-block result-disclosure" data-result-panel>
        <summary className="workspace-block__header result-disclosure__summary">
          <div><span className="eyebrow">{eyebrow}</span><InfoHeading><h2>{title}</h2></InfoHeading><ScopeLabels scope={scope} /></div>
          <DisclosureIndicator />
        </summary>
        <div className="workspace-block__body result-disclosure__body">{children}</div>
      </details>
    );
  }
  return (
    <section id={id} tabIndex={id ? -1 : undefined} className="workspace-block">
      <div className="workspace-block__header">
        <span className="eyebrow">{eyebrow}</span>
        <InfoHeading><h2>{title}</h2></InfoHeading>
        <ScopeLabels scope={scope} />
      </div>
      <div className="workspace-block__body">{children}</div>
    </section>
  );
}

function DisclosureIndicator() {
  return <span className="result-disclosure__indicator" aria-hidden="true"><span className="when-closed">Expand +</span><span className="when-open">Collapse −</span></span>;
}

function ResultDisclosureTools() {
  return (
    <div className="result-disclosure-tools" role="group" aria-label="Result panel visibility">
      <p>Open an analysis section to explore its results.</p>
      <div>
        <button type="button" className="secondary-button" onClick={(event) => setResultPanelsOpen(event.currentTarget.closest('.results-stack'), true)}>Expand all</button>
        <button type="button" className="secondary-button" onClick={(event) => setResultPanelsOpen(event.currentTarget.closest('.results-stack'), false)}>Collapse all</button>
      </div>
    </div>
  );
}

function QueryPanel({
  state,
  setState,
  subtypes,
  geneOptions,
  mutationFeatures,
  backendReady,
  loading,
  runAnalysis,
  recentQueries,
  loadHistory,
  queryMode,
  survivalEndpoints,
  primaryButtonRef,
}) {
  const isMultiGene = queryMode === 'multi';
  const queryKey = isMultiGene ? 'multiGeneQuery' : 'geneQuery';
  const queryValue = state[queryKey];
  const selectedDatasets = state.datasets;
  const availableMutationFeatures = mutationFeatures.filter((feature) =>
    (feature.available_datasets || []).some((dataset) => selectedDatasets.includes(dataset)),
  );

  function updateTargetModality(targetModality) {
    setState((current) => ({
      ...current,
      targetModality,
      datasets: normalizeDatasetsForModality(current.datasets, targetModality),
    }));
  }

  function updateDatasetSelection(value) {
    setState((current) => ({
      ...current,
      datasets: normalizeDatasetsForModality(datasetsFromSelection(value), current.targetModality),
    }));
  }

  function updateMutation(field, value) {
    setState((current) => {
      const nextFilters = { ...current.mutationFilters };
      if (value) nextFilters[field] = value;
      else delete nextFilters[field];
      return { ...current, mutationFilters: nextFilters };
    });
  }

  function selectGeneOption(gene) {
    setState((current) => {
      if (!isMultiGene) return { ...current, [queryKey]: gene };
      const currentGenes = splitTargets(current[queryKey]);
      const lastGene = currentGenes.at(-1) || '';
      const baseGenes = lastGene && gene.startsWith(lastGene) && gene !== lastGene
        ? currentGenes.slice(0, -1)
        : currentGenes;
      const nextGenes = [...new Set([...baseGenes, gene])];
      return { ...current, [queryKey]: nextGenes.join(', ') };
    });
  }

  return (
    <aside className="query-panel">
      <div className="brand-row">
        <div>
          <span className="eyebrow">{PLATFORM_NAME}</span>
          <h1>Evidence Explorer</h1>
        </div>
        <Pill tone="neutral">research</Pill>
      </div>

      <InfoField className="field-group">
        <label htmlFor={`gene-query-${queryMode}`}>
          {isMultiGene ? 'Targets' : 'Target'}
        </label>
        {isMultiGene ? (
          <textarea
            id={`gene-query-${queryMode}`}
            rows={5}
            value={queryValue}
            onChange={(event) => setState((current) => ({ ...current, [queryKey]: event.target.value }))}
            placeholder="ESR1, PGR, FOXA1"
          />
        ) : (
          <input
            id={`gene-query-${queryMode}`}
            className="single-target-input"
            type="text"
            value={queryValue}
            onChange={(event) => setState((current) => ({ ...current, [queryKey]: event.target.value }))}
            placeholder="PIK3CA"
          />
        )}
        <InfoNotice label="Search option information">
          {isMultiGene
            ? 'Enter 2–200 gene, RNA, or protein targets. The set is analyzed together for profile similarity, interactions, pathways, shared drug sensitivity, and multi-target drugs. Larger sets may take longer to analyze.'
            : 'Enter exactly one gene, RNA, or protein target for a focused report.'}
        </InfoNotice>
        <div className="gene-suggestions">
          {geneOptions.slice(0, 8).map((gene) => (
            <button
              key={gene}
              type="button"
              onClick={() => selectGeneOption(gene)}
            >
              {gene}
            </button>
          ))}
        </div>
      </InfoField>

      <InfoField className="field-group">
        <label htmlFor="target-modality">Search target</label>
        <select
          id="target-modality"
          value={state.targetModality}
          onChange={(event) => updateTargetModality(event.target.value)}
        >
          {Object.entries(TARGET_MODALITIES).map(([key, label]) => (
            <option key={key} value={key}>
              {label}
            </option>
          ))}
        </select>
        {state.targetModality === 'protein_expression' && (
          <InfoNotice label="Search option information">Protein data are available for TCGA only.</InfoNotice>
        )}
      </InfoField>

      <div className="field-grid">
        <InfoField className="field-group">
          <label htmlFor="patient-dataset"><ContextLabel type="dataset">Patient dataset</ContextLabel></label>
          <select
            id="patient-dataset"
            value={datasetSelectionValue(state.datasets)}
            onChange={(event) => updateDatasetSelection(event.target.value)}
          >
            {DATASET_OPTIONS.map((option) => (
              <option
                key={option.value}
                value={option.value}
                disabled={!option.modalities.includes(state.targetModality)}
              >
                {option.label}
              </option>
            ))}
          </select>
        </InfoField>
        <InfoField className="field-group">
          <label htmlFor="subtype"><ContextLabel type="patient">Patient subtype for analysis</ContextLabel></label>
          <InfoNotice label="Patient analysis scope">Sets the default patient subtype for cohort-based analyses. Cross-subtype overview plots retain all subtypes for comparison. Individual modules display their analysis scope. Rerun the analysis after changing this selection.</InfoNotice>
          <select
            id="subtype"
            value={state.subtype}
            onChange={(event) => setState((current) => ({
              ...current,
              subtype: event.target.value,
              phenotypeSubtype: event.target.value,
            }))}
          >
            {subtypes.map((subtype) => (
              <option key={subtype} value={subtype}>
                {subtype}
              </option>
            ))}
          </select>
        </InfoField>
      </div>

      {!isMultiGene ? <div className="field-grid">
        <InfoField className="field-group">
          <label htmlFor="method">Method</label>
          <select
            id="method"
            value={state.method}
            onChange={(event) => setState((current) => ({ ...current, method: event.target.value }))}
          >
            <option value="pearson">Pearson</option>
            <option value="spearman">Spearman</option>
          </select>
        </InfoField>
        <InfoField className="field-group">
          <label htmlFor="fdr-filter">FDR</label>
          <select
            id="fdr-filter"
            value={state.fdrFilter}
            onChange={(event) => setState((current) => ({ ...current, fdrFilter: event.target.value }))}
          >
            <option value="all">All</option>
            <option value="0.1">0.10</option>
            <option value="0.05">0.05</option>
            <option value="0.01">0.01</option>
          </select>
        </InfoField>
      </div> : null}

      <InfoField className="field-group">
        <label htmlFor="query-ccle-subtype"><ContextLabel type="cell">CCLE subtype for analysis</ContextLabel></label>
        <select
          id="query-ccle-subtype"
          value={state.ccleSubtype}
          disabled={state.targetModality === 'protein_expression'}
          onChange={(event) => setState((current) => ({ ...current, ccleSubtype: event.target.value }))}
        >
          {subtypes.map((subtype) => (
            <option key={subtype} value={subtype}>{subtype}</option>
          ))}
        </select>
        <InfoNotice label="Search option information">
          CCLE subtypes are heuristic cell-line proxies and are selected independently from patient subtypes.
        </InfoNotice>
      </InfoField>

      {!isMultiGene ? <InfoField className="field-group">
        <label>Evidence</label>
        <div className="toggle-grid">
          {[
            ['genes', 'Genes'],
            ['pathways', 'Pathways'],
            ['drugs', 'Drugs'],
            ['cytokines', 'Cytokines'],
            ['dependency', 'Dependency'],
            ['interactions', 'Interactions'],
            ['tf', 'TF'],
            ['annotations', 'Annotations'],
          ].map(([key, label]) => (
            <ToggleButton
              key={key}
              active={state.evidence[key]}
              onClick={() =>
                setState((current) => ({
                  ...current,
                  evidence: { ...current.evidence, [key]: !current.evidence[key] },
                }))
              }
            >
              {label}
            </ToggleButton>
          ))}
        </div>
      </InfoField> : null}

      {availableMutationFeatures.length ? (
        <InfoField className="field-group">
          <label>TP53 mutation filters</label>
          <InfoNotice label="Search option information">
            Variant type and functional effect use sample-level “contains” matching. Counts can overlap when one sample has multiple TP53 events.
          </InfoNotice>
          <div className="mutation-list">
            {availableMutationFeatures.map((feature) => {
              const counts = {};
              selectedDatasets.forEach((dataset) => {
                Object.entries(feature.by_dataset?.[dataset] || {}).forEach(([value, count]) => {
                  counts[value] = (counts[value] || 0) + count;
                });
              });
              const orderedValues = [
                ...(feature.value_order || []).filter((value) => Object.hasOwn(counts, value)),
                ...Object.keys(counts).filter((value) => !(feature.value_order || []).includes(value)),
              ];
              const selectedValue = state.mutationFilters[feature.field] || '';
              const selectedDescription = feature.value_interpretation?.[selectedValue] || '';
              return (
                <InfoField className="mutation-row" key={feature.field}>
                  <span title={feature.description || ''}>{feature.label || feature.field}</span>
                  <select
                    value={selectedValue}
                    onChange={(event) => updateMutation(feature.field, event.target.value)}
                  >
                    <option value="">Any</option>
                    {orderedValues.map((value) => (
                      <option value={value} key={`${feature.field}-${value}`}>
                        {feature.value_labels?.[value] || value} ({counts[value]})
                      </option>
                    ))}
                  </select>
                  {selectedDescription ? (
                    <div className="mutation-help"><InfoNotice label={`${feature.label || feature.field} interpretation`}>{selectedDescription}</InfoNotice></div>
                  ) : null}
                </InfoField>
              );
            })}
          </div>
        </InfoField>
      ) : null}

      {isMultiGene ? (
        <InfoField className="field-group">
          <label htmlFor="query-survival-endpoint">Query-target survival endpoint</label>
          <select id="query-survival-endpoint" value={state.survivalEndpoint} onChange={(event) => setState((current) => ({ ...current, survivalEndpoint: event.target.value }))}>
            {(survivalEndpoints || []).filter((item) => !item.available_datasets || item.available_datasets.some((dataset) => state.datasets.includes(dataset))).map((item) => (
              <option key={item.key} value={item.key}>{item.label || item.key}</option>
            ))}
          </select>
          <InfoNotice label="Query-target survival endpoint">Each query is tested separately in the selected patient cohort; rerun the analysis after changing the endpoint.</InfoNotice>
        </InfoField>
      ) : null}
      <button ref={primaryButtonRef} className="primary-button" type="button" disabled={loading || !backendReady} onClick={runAnalysis}>
        {!backendReady
          ? 'Preparing analysis service...'
          : loading
          ? 'Running...'
          : isMultiGene ? 'Analyze target set' : 'Run single-target analysis'}
      </button>
      {!backendReady ? (
        <p className="service-status" role="status">
          The data catalog is loading. Analysis will be enabled automatically when it is ready.
        </p>
      ) : null}

      {recentQueries.length ? (
        <div className="history-list">
          <label>Recent</label>
          {recentQueries.map((item) => (
            <button key={item.id} type="button" onClick={() => loadHistory(item.snapshot, item.page)}>
              {item.summary}
            </button>
          ))}
        </div>
      ) : null}
    </aside>
  );
}

function AnalysisControls({
  state,
  setState,
  subtypes,
  survivalEndpoints,
  stageFeatures,
  stageValueOptions,
  stageValueLoading,
  loading,
  runAnalysis,
  buttonLabel = 'Run',
  loadingLabel = 'Running...',
}) {
  const selectedDatasets = state.datasets;
  const availableSurvivalEndpoints = survivalEndpoints.filter(
    (item) => !item.available_datasets || item.available_datasets.some((dataset) => selectedDatasets.includes(dataset)),
  );
  const availableStageFeatures = stageFeatures.filter(
    (item) => !item.available_datasets || item.available_datasets.some((dataset) => selectedDatasets.includes(dataset)),
  );
  const selectedStageValues = state.stageFilters?.[state.stageFeature] || [];

  function updateStageFeature(stageFeature) {
    setState((current) => ({ ...current, stageFeature }));
  }

  function toggleStageValue(value, checked) {
    setState((current) => {
      const currentValues = current.stageFilters?.[current.stageFeature] || [];
      const nextValues = checked
        ? [...new Set([...currentValues, value])]
        : currentValues.filter((item) => item !== value);
      const nextFilters = { ...(current.stageFilters || {}) };
      if (nextValues.length) nextFilters[current.stageFeature] = nextValues;
      else delete nextFilters[current.stageFeature];
      return { ...current, stageFilters: nextFilters };
    });
  }

  function clearCurrentStageFilter() {
    setState((current) => {
      const nextFilters = { ...(current.stageFilters || {}) };
      delete nextFilters[current.stageFeature];
      return { ...current, stageFilters: nextFilters };
    });
  }

  return (
    <section className="analysis-controls">
      <div className="analysis-controls__header">
        <div>
          <span className="eyebrow">Controls</span>
          <h3>Stage and Survival</h3>
        </div>
        <button className="secondary-button" type="button" disabled={loading} onClick={runAnalysis}>
          {loading ? loadingLabel : buttonLabel}
        </button>
      </div>
      <div className="analysis-controls__grid analysis-controls__grid--three">
        <InfoField className="field-group">
          <label htmlFor="phenotype-patient-subtype"><ContextLabel type="patient">Patient subtype</ContextLabel></label>
          <select
            id="phenotype-patient-subtype"
            value={state.phenotypeSubtype}
            onChange={(event) => setState((current) => ({ ...current, phenotypeSubtype: event.target.value }))}
          >
            {subtypes.map((subtype) => (
              <option key={subtype} value={subtype}>{subtype}</option>
            ))}
          </select>
          <InfoNotice label="Search option information">Applied to both stage and survival panels.</InfoNotice>
        </InfoField>
        <InfoField className="field-group">
          <label htmlFor="stage-feature">Stage type</label>
          <select
            id="stage-feature"
            value={state.stageFeature}
            onChange={(event) => updateStageFeature(event.target.value)}
          >
            {(availableStageFeatures.length ? availableStageFeatures : [{ key: state.stageFeature, label: state.stageFeature }]).map((item) => (
              <option key={item.key} value={item.key}>
                {item.label || item.key}
              </option>
            ))}
          </select>
        </InfoField>
        <InfoField className="field-group">
          <label htmlFor="survival-endpoint">Survival</label>
          <select
            id="survival-endpoint"
            value={state.survivalEndpoint}
            onChange={(event) => setState((current) => ({ ...current, survivalEndpoint: event.target.value }))}
          >
            {(availableSurvivalEndpoints.length ? availableSurvivalEndpoints : [{ key: state.survivalEndpoint, label: state.survivalEndpoint }]).map((item) => (
              <option key={item.key} value={item.key}>
                {item.label || item.key}
              </option>
            ))}
          </select>
        </InfoField>
      </div>
      <InfoField className="field-group">
        <div className="inline-label-row">
          <label>Stage groups</label>
          {selectedStageValues.length ? (
            <button type="button" className="text-button" onClick={clearCurrentStageFilter}>
              All
            </button>
          ) : (
            <span className="field-note">All</span>
          )}
        </div>
        <div className="stage-option-grid stage-option-grid--wide">
          {stageValueLoading ? (
            <span className="field-note" role="status">Loading stage counts...</span>
          ) : stageValueOptions.length ? (
            stageValueOptions.map((item) => (
              <label key={item.value} className="stage-option">
                <input
                  type="checkbox"
                  checked={selectedStageValues.includes(item.value)}
                  onChange={(event) => toggleStageValue(item.value, event.target.checked)}
                />
                <span>{item.label || item.value}</span>
                <strong>n={niceCount(item.sample_count)}</strong>
              </label>
            ))
          ) : (
            <span className="field-note">No stage groups are available for the current filters.</span>
          )}
        </div>
      </InfoField>
    </section>
  );
}

function GeneTabs({ analyses, activeGene, setActiveGene }) {
  if (!analyses.length) return null;
  return (
    <div className="gene-tabs">
      {analyses.map((item) => (
        <button
          key={item.gene}
          type="button"
          className={item.gene === activeGene ? 'active' : ''}
          onClick={() => setActiveGene(item.gene)}
        >
          {item.gene}
          {item.error ? <span className="tab-dot tab-dot--error" /> : <span className="tab-dot" />}
        </button>
      ))}
    </div>
  );
}

function CohortSummary({ result }) {
  const cohort = result?.correlation?.cohort_definition;
  if (!cohort) return null;
  const targetScoring = result?.correlation?.method?.target_scoring;
  return (
    <div className="summary-strip">
      <Stat label="Patient samples" value={niceCount(cohort.patient_sample_count)} />
      <Stat label="CCLE lines" value={niceCount(cohort.ccle_sample_count)} />
      <Stat label="Patient cohorts" value={(cohort.contributing_patient_datasets || []).join(' + ') || 'NA'} />
      <Stat label="Target basis" value={targetScoreAxisLabel(targetScoring)} />
      <Stat label="Patient subtype" value={cohort.patient_subtype || cohort.subtype || 'All'} />
      <Stat label="CCLE subtype" value={cohort.ccle_subtype || 'All'} />
    </div>
  );
}

function ObservationBoxplot({ panel, title, selectedSubtype = 'All' }) {
  const [hoveredObservation, setHoveredObservation] = useState(null);
  const points = (panel?.points || []).filter((point) => hasFiniteMetric(point.value));
  if (!points.length) {
    return <div className="empty-visual">No target-expression observations are available for this overview.</div>;
  }
  const subtypeOrder = DEFAULT_SUBTYPES.filter((subtype) => subtype !== 'All');
  const availableSubtypes = [...new Set(points.map((point) => point.subtype || 'Unassigned/Unknown'))]
    .sort((a, b) => {
      const aIndex = subtypeOrder.indexOf(a);
      const bIndex = subtypeOrder.indexOf(b);
      if (aIndex !== bIndex) return (aIndex < 0 ? 999 : aIndex) - (bIndex < 0 ? 999 : bIndex);
      return a.localeCompare(b);
    });
  const groups = availableSubtypes.map((subtype) => {
    const groupPoints = points.filter((point) => (point.subtype || 'Unassigned/Unknown') === subtype);
    const values = groupPoints.map((point) => Number(point.value)).sort((a, b) => a - b);
    const q1 = quantileSorted(values, 0.25);
    const median = quantileSorted(values, 0.5);
    const q3 = quantileSorted(values, 0.75);
    const iqr = q3 - q1;
    const lowerFence = q1 - 1.5 * iqr;
    const upperFence = q3 + 1.5 * iqr;
    const inliers = values.filter((value) => value >= lowerFence && value <= upperFence);
    return {
      subtype,
      points: groupPoints,
      q1,
      median,
      q3,
      lowerWhisker: inliers[0] ?? values[0],
      upperWhisker: inliers[inliers.length - 1] ?? values[values.length - 1],
    };
  });
  const width = Math.max(620, 150 + groups.length * 116);
  const height = 410;
  const left = 82;
  const right = width - 26;
  const top = 28;
  const bottom = height - 82;
  const [minValue, maxValue] = numericExtent(points.map((point) => point.value), 0.06);
  const yTicks = Array.from({ length: 5 }, (_, index) => minValue + ((maxValue - minValue) * index) / 4);
  const slotWidth = (right - left) / groups.length;
  const boxWidth = Math.min(68, Math.max(34, slotWidth * 0.42));
  const yScale = (value) => bottom - ((Number(value) - minValue) / (maxValue - minValue || 1)) * (bottom - top);
  const isCellLinePanel = panel.observation_type === 'cell_line';

  return (
    <div className="visual-shell observation-boxplot-shell">
      {selectedSubtype !== 'All' && !availableSubtypes.includes(selectedSubtype) ? (
        <p className="scatter-view-note">No measured observations for the selected subtype ({selectedSubtype}) in this overview; other subtypes remain visible for comparison.</p>
      ) : null}
      <svg
        viewBox={`0 0 ${width} ${height}`}
        className="chart-svg observation-boxplot-svg"
        role="img"
        aria-label={`${title}; Tukey boxplots with every observation overlaid; selected analysis subtype: ${selectedSubtype}`}
      >
        {yTicks.map((tick) => (
          <g key={`overview-y-${tick}`}>
            <line x1={left} y1={yScale(tick)} x2={right} y2={yScale(tick)} className="chart-grid-line" />
            <text x={left - 11} y={yScale(tick) + 4} className="chart-axis-text" textAnchor="end">
              {niceR(tick)}
            </text>
          </g>
        ))}
        <line x1={left} y1={bottom} x2={right} y2={bottom} className="axis-line" />
        <line x1={left} y1={top} x2={left} y2={bottom} className="axis-line" />
        <text
          x="19"
          y={(top + bottom) / 2}
          className="chart-axis-label"
          textAnchor="middle"
          transform={`rotate(-90 19 ${(top + bottom) / 2})`}
        >
          {panel.value_label || 'Target score'}
        </text>
        {groups.map((group, groupIndex) => {
          const center = left + (groupIndex + 0.5) * slotWidth;
          const jitterRadius = Math.min(34, slotWidth * 0.34);
          return (
            <g key={`${title}-${group.subtype}`} data-subtype={group.subtype} data-selected-subtype={group.subtype === selectedSubtype ? 'true' : undefined}>
              {group.subtype === selectedSubtype ? <rect x={center - slotWidth * 0.46} y={top - 8} width={slotWidth * 0.92} height={bottom - top + 67} rx="7" className="observation-selected-subtype" /> : null}
              <line x1={center} y1={yScale(group.lowerWhisker)} x2={center} y2={yScale(group.upperWhisker)} className="observation-box-whisker" />
              <line x1={center - boxWidth * 0.28} y1={yScale(group.lowerWhisker)} x2={center + boxWidth * 0.28} y2={yScale(group.lowerWhisker)} className="observation-box-whisker" />
              <line x1={center - boxWidth * 0.28} y1={yScale(group.upperWhisker)} x2={center + boxWidth * 0.28} y2={yScale(group.upperWhisker)} className="observation-box-whisker" />
              <rect
                x={center - boxWidth / 2}
                y={yScale(group.q3)}
                width={boxWidth}
                height={Math.max(3, yScale(group.q1) - yScale(group.q3))}
                className="observation-box-fill"
              />
              <line
                x1={center - boxWidth / 2}
                y1={yScale(group.median)}
                x2={center + boxWidth / 2}
                y2={yScale(group.median)}
                className="observation-box-median"
              />
              {group.points.map((point) => {
                const pointKey = `${point.dataset}-${point.observation_id}`;
                const pointX = center + stablePointJitter(pointKey, jitterRadius);
                const pointY = yScale(point.value);
                const isActive = hoveredObservation?.key === pointKey;
                const tooltipPayload = {
                  key: pointKey,
                  point,
                  x: pointX,
                  y: pointY,
                };
                const accessibleLabel = `${point.observation_label}, ${point.subtype}, ${panel.value_label || 'value'} ${niceR(point.value)}`;
                return (
                  <circle
                    key={pointKey}
                    cx={pointX}
                    cy={pointY}
                    r={isActive ? 6.5 : (isCellLinePanel ? 4 : 2.8)}
                    className={`observation-point observation-point--${panel.observation_type}${isActive ? ' observation-point--active' : ''}`}
                    tabIndex={isCellLinePanel ? 0 : undefined}
                    role={isCellLinePanel ? 'img' : undefined}
                    aria-label={isCellLinePanel ? accessibleLabel : undefined}
                    onMouseEnter={isCellLinePanel ? () => setHoveredObservation(tooltipPayload) : undefined}
                    onMouseLeave={isCellLinePanel ? () => setHoveredObservation(null) : undefined}
                    onFocus={isCellLinePanel ? () => setHoveredObservation(tooltipPayload) : undefined}
                    onBlur={isCellLinePanel ? () => setHoveredObservation(null) : undefined}
                  >
                    {!isCellLinePanel ? (
                      <title>{`${point.observation_label} · ${point.dataset} · ${point.subtype} · ${panel.value_label || 'value'}=${niceR(point.value)}`}</title>
                    ) : null}
                  </circle>
                );
              })}
              <text x={center} y={bottom + 20} className="axis-tick" textAnchor="middle">
                {shortSubtypeLabel(group.subtype)}
              </text>
              <text x={center} y={bottom + 38} className="chart-caption" textAnchor="middle">
                n={niceCount(group.points.length)}
              </text>
              {group.subtype === selectedSubtype ? <text x={center} y={bottom + 55} className="observation-selected-label" textAnchor="middle">Selected</text> : null}
            </g>
          );
        })}
        <text x={(left + right) / 2} y={height - 10} className="chart-axis-label" textAnchor="middle">
          Molecular subtype
        </text>
        {isCellLinePanel && hoveredObservation ? (() => {
          const tooltipWidth = 228;
          const tooltipHeight = 70;
          const tooltipX = Math.max(6, Math.min(width - tooltipWidth - 6, hoveredObservation.x - tooltipWidth / 2));
          const tooltipY = hoveredObservation.y > top + tooltipHeight + 18
            ? hoveredObservation.y - tooltipHeight - 12
            : hoveredObservation.y + 12;
          return (
            <g className="observation-tooltip" aria-hidden="true">
              <rect
                x={tooltipX}
                y={tooltipY}
                width={tooltipWidth}
                height={tooltipHeight}
                rx="8"
                className="observation-tooltip__box"
              />
              <text x={tooltipX + 12} y={tooltipY + 21} className="observation-tooltip__title">
                {hoveredObservation.point.observation_label}
              </text>
              <text x={tooltipX + 12} y={tooltipY + 41} className="observation-tooltip__detail">
                {`Subtype: ${hoveredObservation.point.subtype}`}
              </text>
              <text x={tooltipX + 12} y={tooltipY + 59} className="observation-tooltip__detail">
                {`${panel.value_label || 'Value'}: ${niceR(hoveredObservation.point.value)}`}
              </text>
            </g>
          );
        })() : null}
      </svg>
    </div>
  );
}

function TargetExpressionOverview({ overview, error, result }) {
  const selectedPatientSubtype = completedSubtype(result);
  const selectedCellSubtype = completedSubtype(result, 'cell');
  const comparisonScope = ['Comparison · All subtypes', 'Full-cohort overview · Search filters not applied'];
  if (error) return (
    <WorkspaceBlock title="Target Expression Overview" eyebrow="Cross-subtype comparison" scope={comparisonScope}>
      <WarningNotice label="Target-expression overview warnings">{error}</WarningNotice>
    </WorkspaceBlock>
  );
  if (!overview) return null;
  const request = overview.request || {};
  const targetLabel = request.target_type === 'signature'
    ? `${niceCount((request.target_items || []).length)}-gene signature`
    : (request.target_items || [])[0] || 'Target';
  const patientDatasets = [...new Set((overview.patient?.points || []).map((point) => point.dataset))].join(' + ') || 'Patient cohort';
  return (
    <WorkspaceBlock title="Target Expression Overview" eyebrow="Cross-subtype comparison" scope={comparisonScope}>
      <InfoNotice label="About this analysis">
        This overview always includes every available subtype in the selected patient dataset and every retained CCLE breast cancer cell line. Search subtype, stage, and advanced filters are intentionally not applied. Boxes show Q1–Q3 and the median; whiskers use 1.5×IQR, and every observation is overlaid as a point.
      </InfoNotice>
      <Section
        title={`${targetLabel} Across ${patientDatasets} Patient Subtypes`}
        scope={[`Comparison · ${patientDatasets} · All subtypes`, 'Search filters not applied', `Selected for patient analysis: ${selectedPatientSubtype}`]}
        eyebrow={<ContextLabel type="patient">Patient samples</ContextLabel>}
        action={<span className="row-count">n={niceCount(overview.patient?.observation_count)}</span>}
      >
        <ObservationBoxplot panel={overview.patient} title={`${targetLabel} patient subtype distribution`} selectedSubtype={selectedPatientSubtype} />
      </Section>
      <Section
        title={`${targetLabel} Across CCLE Cell-line Subtypes`}
        scope={['Comparison · CCLE · All cell-line subtypes', 'Search filters not applied', `Selected for CCLE analysis: ${selectedCellSubtype}`]}
        eyebrow={<ContextLabel type="cell">Breast cancer cell lines</ContextLabel>}
        action={<span className="row-count">n={niceCount(overview.ccle?.observation_count)}</span>}
      >
        {overview.ccle?.available ? (
          <>
            <ObservationBoxplot panel={overview.ccle} title={`${targetLabel} CCLE cell-line subtype distribution`} selectedSubtype={selectedCellSubtype} />
            <InfoNotice label="About this analysis">Each point is one cell line; hover a point to see its cell-line name, subtype, and value.</InfoNotice>
          </>
        ) : (
          <div className="empty-visual">{overview.ccle?.unavailable_reason || 'CCLE target expression is unavailable.'}</div>
        )}
      </Section>
    </WorkspaceBlock>
  );
}

function MultiGeneTargetSummary({ result }) {
  const request = result?.correlation?.request || {};
  if (request.target_type !== 'signature') return null;
  const patientResolution = result?.correlation?.statistics?.patient_target_resolution || {};
  const ccleResolution = result?.correlation?.statistics?.ccle_target_resolution || {};
  const requested = patientResolution.requested_items || request.target_items || [];
  const patientResolved = patientResolution.resolved_items || [];
  const patientMissing = patientResolution.missing_items || [];
  const ccleResolved = ccleResolution.resolved_items || [];
  const ccleMissing = ccleResolution.missing_items || [];
  return (
    <Section
      title="Multi-gene Signature"
      eyebrow="Combined target definition"
      action={<Pill tone="neutral">{targetScoreAxisLabel(result?.correlation?.method?.target_scoring)}</Pill>}
    >
      <div className="summary-strip">
        <Stat label="Requested genes" value={requested.join(', ') || 'NA'} />
        <Stat label="Patient resolved" value={patientResolved.join(', ') || 'None'} />
        <Stat label="Patient missing" value={patientMissing.join(', ') || 'None'} />
        <Stat label="CCLE resolved" value={ccleResolved.join(', ') || 'None'} />
        <Stat label="CCLE missing" value={ccleMissing.join(', ') || 'None'} />
      </div>
      {patientResolved.length === 1 ? (
        <WarningNotice>
          Only one input gene resolved in the patient matrix, so the patient target is effectively a single-gene score rather than a multi-gene signature.
        </WarningNotice>
      ) : null}
      {request.target_modality === 'gene_expression' && ccleResolved.length === 1 ? (
        <WarningNotice>
          Only one input gene resolved in CCLE, so the CCLE AUC target is effectively a single-gene score.
        </WarningNotice>
      ) : null}
      <InfoNotice label="About this analysis">
        Correlation, stage, survival, pathway, and CCLE AUC panels use the combined signature score. Relationship-database and dependency panels remain gene-level evidence for individual signature members.
      </InfoNotice>
    </Section>
  );
}

function GeneSetSimilarityHeatmap({ payload }) {
  const names = payload?.matrix_order || [];
  if (!names.length) return null;
  const correlations = new Map();
  (payload.pairwise || []).forEach((row) => {
    correlations.set(`${row.feature_a}|${row.feature_b}`, row.rho);
    correlations.set(`${row.feature_b}|${row.feature_a}`, row.rho);
  });
  const gridStyle = { gridTemplateColumns: `minmax(112px, 1.4fr) repeat(${names.length}, minmax(66px, 1fr))` };
  return (
    <div className="gene-set-heatmap" style={gridStyle}>
      <div className="heatmap-corner" />
      {names.map((name) => <div className="heatmap-axis" key={`column-${name}`}>{name}</div>)}
      {names.flatMap((rowName) => [
        <div className="heatmap-axis heatmap-axis--row" key={`row-${rowName}`}>{rowName}</div>,
        ...names.map((columnName) => {
          const value = rowName === columnName ? 1 : correlations.get(`${rowName}|${columnName}`);
          return (
            <div
              className="heatmap-cell"
              key={`${rowName}-${columnName}`}
              style={{ background: correlationColor(value) }}
              title={`${rowName} vs ${columnName}: Spearman rho=${niceR(value)}`}
            >
              {niceR(value)}
            </div>
          );
        }),
      ])}
    </div>
  );
}

function SharedTFEvidence({ payload }) {
  if (!payload) return null;
  const queryCount = (payload.query_genes || []).length;
  const queryTFs = payload.query_tfs || [];
  const withoutTF = payload.queries_without_tf_evidence || [];
  const evidenceColumns = [
    { key: 'tf_gene', label: 'TF' },
    { key: 'target_gene', label: 'Bound target gene' },
    {
      key: 'supporting_experiment_count', label: 'Supporting / total experiments',
      render: (row) => `${niceCount(row.supporting_experiment_count)} / ${niceCount(row.total_experiment_count)}`,
    },
    { key: 'max_binding_score', label: 'Max binding score', render: (row) => niceR(row.max_binding_score) },
    {
      key: 'source_url', label: 'Source',
      render: (row) => /^https:\/\//.test(row.source_url || '')
        ? <a href={row.source_url} target="_blank" rel="noreferrer">ChIP-Atlas data</a> : '—',
    },
  ];
  return (
    <InfoScope><div className="shared-tf-evidence" id="evidence-shared-tf" tabIndex={-1}>
      <InfoHeading><div className="eyebrow">Shared TF binding evidence · ChIP-Atlas</div></InfoHeading>
      <ScopeLabels scope={REFERENCE_SCOPE} />
      <InfoNotice label="About this analysis">
        Complementary to expression similarity: these tables look up all requested gene symbols
        ({(payload.query_genes || []).join(', ')}), including inputs without usable measured profiles.
        Patient cohort, subtype, TP53/stage filters and the similarity-view selector above do not filter these source-wide records.
        A shared result requires at least two distinct queries, not two experiments.
      </InfoNotice>
      {!payload.available ? (
        <div className="alert" role="status">{payload.warnings?.join(' ') || 'ChIP-Atlas shared TF evidence is unavailable.'}</div>
      ) : (
        <>
          <InfoNotice label="ChIP-Atlas evidence scope">
            Binding near a gene’s TSS suggests a candidate relationship, not proven regulation, activation or repression.
            {' '}The current snapshot covers {niceCount(payload.available_tf_count)} ChIP-Atlas Target Genes antigens with binding evidence.
            {' '}The source category “TFs and others” includes transcription factors and other binding proteins; absence does not rule out a TF role or binding.
            {' '}{(payload.source_metadata || []).map((item) => `${item.genome_build}, TSS ±${item.tss_window_kb} kb, ${item.context_scope}, downloaded ${item.download_date}`).join(' · ')}.
            {' '}Positive binding support is used without a significance/FDR threshold; broad overlaps can occur.
          </InfoNotice>
          <InfoNotice label="About this analysis">
            Ranked by number of matched queries, then minimum supporting experiments across matched pairs,
            then the sum of pair-level experiment counts. Counts across pairs can include the same experiments.
            Tables and exports contain the displayed top-ranked results; total matches are shown separately.
          </InfoNotice>
          {['upstream', 'downstream'].map((direction) => {
            const upstream = direction === 'upstream';
            const block = payload[direction] || {};
            const rows = block.results || [];
            const denominator = upstream ? queryCount : queryTFs.length;
            return (
              <InfoScope key={direction}><div className="shared-tf-panel" id={`evidence-shared-tf-${direction}`} tabIndex={-1} data-shared-tf-direction={direction}>
                <InfoHeading><h3>{upstream ? 'Shared upstream TFs / binding proteins' : 'Shared downstream target genes'}</h3></InfoHeading>
                <InfoNotice label="About this analysis">
                  {upstream
                    ? 'TFs and other binding proteins with ChIP-Atlas support near at least two query genes: antigen → query genes.'
                    : 'Genes with ChIP-Atlas binding support from at least two query antigens: query antigens → target gene. These downstream genes are not necessarily TFs.'}
                </InfoNotice>
                {!upstream ? (
                  <p className="scatter-view-note">
                    Queries with antigen binding evidence: <strong>{queryTFs.join(', ') || 'None found'}</strong>.
                    {withoutTF.length ? ` No antigen binding evidence found for: ${withoutTF.join(', ')} (not a non-TF classification).` : ''}
                  </p>
                ) : null}
                <div className="summary-strip">
                  <Stat label="Total shared matches" value={niceCount(block.total_count)} />
                  <Stat label="Top results shown" value={niceCount(rows.length)} />
                  <Stat label={upstream ? 'Query genes' : 'Query antigens with evidence'} value={niceCount(denominator)} />
                </div>
                <PaginatedDataTable
                  rows={rows}
                  defaultPageSize={25}
                  columns={[
                    { key: 'gene', label: upstream ? 'Shared upstream TF / binding protein' : 'Shared downstream gene' },
                    { key: 'matched_query_count', label: upstream ? 'Query genes matched' : 'Query antigens matched', render: (row) => `${row.matched_query_count}/${denominator}` },
                    { key: 'matched_queries', label: upstream ? 'Bound query genes' : 'Binding query antigens', render: (row) => <span className="target-match-list">{(row.matched_queries || []).join(', ')}</span> },
                    { key: 'min_pair_experiments', label: 'Min supporting experiments per pair', render: (row) => niceCount(row.min_pair_experiments) },
                    {
                      key: 'evidence', label: 'Directed binding evidence',
                      render: (row) => (
                        <details className="shared-tf-pair-details">
                          <summary>View {row.evidence?.length || 0} antigen → gene pairs</summary>
                          <DataTable rows={row.evidence || []} columns={evidenceColumns} />
                        </details>
                      ),
                    },
                  ]}
                  empty={!upstream && block.status === 'insufficient_query_tfs'
                    ? 'Fewer than two queries have antigen binding evidence in local ChIP-Atlas data; no shared downstream targets can be reported.'
                    : `No ${upstream ? 'upstream TF' : 'downstream target gene'} has binding support for at least two distinct queries in local ChIP-Atlas data.`}
                />
              </div></InfoScope>
            );
          })}
        </>
      )}
    </div></InfoScope>
  );
}

function GeneSetSimilarityWorkspace({ result }) {
  const [similarFeatureView, setSimilarFeatureView] = useState('shared');
  const similarity = result?.geneSet?.similarity;
  if (!similarity) return null;
  const clusterRows = (similarity.clusters || []).map((cluster) => ({
    ...cluster,
    members_label: (cluster.members || []).join(', '),
  }));
  const similarFeatureSearch = similarity.similar_features || {};
  const targetViews = similarFeatureSearch.by_target || [];
  const availableViews = new Set(['shared', ...targetViews.map((item) => item.target)]);
  const activeSimilarFeatureView = availableViews.has(similarFeatureView) ? similarFeatureView : 'shared';
  const selectedTargetView = targetViews.find((item) => item.target === activeSimilarFeatureView);
  const similarRows = activeSimilarFeatureView === 'shared'
    ? similarFeatureSearch.shared_results || []
    : selectedTargetView?.results || [];
  const supportThreshold = similarFeatureSearch.support_threshold_rho ?? 0.3;
  const pointRows = [...(similarity.points || [])].sort((a, b) => a.cluster_id - b.cluster_id || a.name.localeCompare(b.name));
  return (
    <WorkspaceBlock id="evidence-similarity" title="Set Similarity and Unsupervised Groups" eyebrow="Cohort-specific molecular profiles" scope={[patientAnalysisScope(result.geneSet), REFERENCE_SCOPE]}>
      <div className="summary-strip">
        <Stat label="Input features" value={niceCount(pointRows.length)} />
        <Stat label="Patient samples" value={niceCount(similarity.sample_count)} />
        <Stat label="Detected groups" value={niceCount(similarity.cluster_count)} />
        <Stat label="Silhouette" value={niceR(similarity.silhouette_score)} />
      </div>
      <InfoNotice label="About grouping and medoids">
        {similarity.cluster_selection} A thicker outline marks each group medoid—the observed input feature with the smallest average distance to its group.
      </InfoNotice>
      <Section title="Pairwise Similarity Matrix" eyebrow="Spearman rho" scope={patientAnalysisScope(result.geneSet)}>
        <GeneSetSimilarityHeatmap payload={similarity} />
      </Section>
      <Section title="Group Membership and Center Distance" eyebrow="Average-linkage clustering" scope={patientAnalysisScope(result.geneSet)}>
        <DataTable
          rows={pointRows}
          columns={[
            { key: 'name', label: 'Feature' },
            { key: 'cluster_id', label: 'Group', render: (row) => <Pill tone="neutral">{row.cluster_id}</Pill> },
            { key: 'is_medoid', label: 'Group center', render: (row) => row.is_medoid ? 'Medoid' : '—' },
            { key: 'distance_to_medoid', label: 'Distance to medoid', render: (row) => niceR(row.distance_to_medoid) },
            { key: 'distance_to_prototype', label: 'Distance to prototype', render: (row) => niceR(row.distance_to_prototype) },
          ]}
        />
        <DataTable
          rows={clusterRows}
          columns={[
            { key: 'cluster_id', label: 'Group' },
            { key: 'medoid', label: 'Medoid' },
            { key: 'members_label', label: 'Members' },
            { key: 'mean_within_distance', label: 'Mean within-group distance', render: (row) => niceR(row.mean_within_distance) },
          ]}
        />
        {(similarity.cluster_center_distances || []).length ? (
          <DataTable
            rows={similarity.cluster_center_distances}
            columns={[
              { key: 'cluster_a', label: 'Group A' },
              { key: 'cluster_b', label: 'Group B' },
              { key: 'prototype_rho', label: 'Prototype rho', render: (row) => niceR(row.prototype_rho) },
              { key: 'prototype_distance', label: 'Center-to-center distance', render: (row) => niceR(row.prototype_distance) },
            ]}
          />
        ) : null}
      </Section>
      <Section title="Similar Measured Features" eyebrow="Direct similarity to the input targets">
        <div className="similar-feature-toolbar">
          <label>
            <span>Show features</span>
            <select
              value={activeSimilarFeatureView}
              onChange={(event) => setSimilarFeatureView(event.target.value)}
            >
              <option value="shared">
                Shared by {similarFeatureSearch.minimum_shared_target_count || 2}+ input targets
              </option>
              {targetViews.map((item) => (
                <option value={item.target} key={item.target}>Similar to {item.target}</option>
              ))}
            </select>
          </label>
          <InfoNotice label="Similar-feature selection">
            Every candidate is compared directly with each input target. A target counts as supported when
            Spearman rho is at least {niceR(supportThreshold)}; unsupervised groups and prototypes do not affect this ranking.
          </InfoNotice>
        </div>
        <div className="summary-strip">
          <Stat label="Matches in this view" value={niceCount(similarRows.length)} />
          <Stat label="Similarity threshold" value={`rho ≥ ${niceR(supportThreshold)}`} />
          <Stat label="Input targets" value={niceCount(targetViews.length)} />
        </div>
        <PaginatedDataTable
          rows={similarRows}
          defaultPageSize={25}
          columns={[
            { key: 'name', label: 'Similar feature' },
            ...(activeSimilarFeatureView === 'shared' ? [
              { key: 'best_matching_target', label: 'Closest input' },
              { key: 'best_rho', label: 'Best rho', render: (row) => niceR(row.best_rho) },
            ] : [
              {
                key: 'selected_target_rho',
                label: `rho to ${activeSimilarFeatureView}`,
                render: (row) => niceR(row.selected_target_rho),
              },
            ]),
            {
              key: 'supporting_targets',
              label: 'Similar input targets',
              render: (row) => (
                <span
                  className="target-match-list"
                  title={(row.target_correlations || []).map((item) => `${item.target}: ${niceR(item.rho)}`).join(' · ')}
                >
                  {(row.supporting_targets || []).join(', ') || '—'}
                </span>
              ),
            },
            {
              key: 'supporting_target_count',
              label: 'Inputs supported',
              render: (row) => `${row.supporting_target_count}/${row.target_count}`,
            },
            { key: 'mean_rho_all_targets', label: 'Mean rho across inputs', render: (row) => niceR(row.mean_rho_all_targets) },
            { key: 'prognosis', label: 'Prognosis', render: (row) => <PrognosisCell result={result} gene={row.name} /> },
            { key: 'drug_relevance', label: 'Drug relevance', render: (row) => <DrugRelevanceCell result={result} gene={row.name} /> },
            { key: 'fda_drugs', label: 'FDA-verified drugs', render: (row) => <GeneFdaDrugCell result={result} gene={row.name} /> },
          ]}
          empty={activeSimilarFeatureView === 'shared'
            ? `No measured feature reached rho ≥ ${niceR(supportThreshold)} with at least ${similarFeatureSearch.minimum_shared_target_count || 2} input targets.`
            : `No measured feature reached rho ≥ ${niceR(supportThreshold)} with ${activeSimilarFeatureView}.`}
        />
        <SharedTFEvidence payload={result.geneSet.shared_tf_evidence} />
      </Section>
    </WorkspaceBlock>
  );
}

function GeneSetInputInteractionWorkspace({ result }) {
  const targets = result?.geneSet?.target_resolution?.requested_items || [];
  if (targets.length < 2) return null;
  return (
    <WorkspaceBlock title="Interaction evidence by source" eyebrow="Input relationships and one-hop shared partners" scope={REFERENCE_SCOPE}>
      <SourceInteractionNetwork targets={targets} request={apiPost} downloadText={downloadText} encodeCsv={encodeCsv} />
    </WorkspaceBlock>
  );
}

function GeneSetPathwayWorkspace({ result }) {
  const payload = result?.geneSet?.pathway_enrichment;
  if (!payload) return null;
  const rows = (payload.analyses || []).flatMap((analysis) =>
    (analysis.results || []).map((row) => ({
      ...row,
      scope_label: analysis.scope === 'all_inputs' ? 'All inputs' : `Group ${analysis.cluster_id}`,
    }))
  );
  return (
    <WorkspaceBlock id="evidence-pathways" title="Pathway Enrichment" eyebrow="Over-representation analysis" scope={patientAnalysisScope(result.geneSet)}>
      <InfoNotice label="About this analysis">
        Tested separately for all resolved inputs and each detected group. The background contains {niceCount(payload.background_feature_count)} features measurable in the selected patient matrix; FDR is adjusted within each analysis.
      </InfoNotice>
      <PaginatedDataTable
        rows={rows}
        columns={[
          { key: 'scope_label', label: 'Set' },
          { key: 'pathway_name', label: 'Pathway' },
          { key: 'source', label: 'Source' },
          { key: 'overlap_count', label: 'Overlap', render: (row) => `${row.overlap_count}/${row.query_gene_count}` },
          { key: 'overlap_genes', label: 'Input genes', render: (row) => (row.overlap_genes || []).join(', ') },
          { key: 'p_value', label: 'P', render: (row) => niceP(row.p_value) },
          { key: 'fdr', label: 'FDR', render: (row) => <Pill tone={row.significant ? 'good' : 'muted'}>{niceP(row.fdr)}</Pill> },
        ]}
        empty="No pathway contains at least two resolved input features."
      />
    </WorkspaceBlock>
  );
}

function GeneSetDrugWorkspace({ result }) {
  const sensitivity = result?.geneSet?.shared_drug_sensitivity;
  const targets = result?.geneSet?.multi_target_drugs;
  if (!sensitivity && !targets) return null;
  return (
    <WorkspaceBlock title="Shared Drug Evidence" eyebrow="Sensitivity associations and target annotations are kept separate" scope={[cellAnalysisScope(sensitivity), REFERENCE_SCOPE]}>
      <Section
        id="evidence-sensitivity"
        title="Shared CCLE Sensitivity Associations"
        scope={cellAnalysisScope(sensitivity)}
        eyebrow="Higher expression associated with lower AUC"
        action={sensitivity?.available ? <span className="row-count">CCLE n={niceCount(sensitivity.cell_line_count)}</span> : null}
      >
        {sensitivity?.available ? (
          <>
            <InfoNotice label="About this analysis">
              A row requires Spearman rho ≤ {niceR(sensitivity.sensitivity_threshold)} for at least {niceCount(sensitivity.minimum_gene_count)} input genes. This is association screening, not evidence that the drug directly targets those genes.
            </InfoNotice>
            <DataTable
              rows={sensitivity.results || []}
              columns={[
                { key: 'drug_name', label: 'Drug' },
                { key: 'sensitive_gene_count', label: 'Sensitive genes' },
                { key: 'matched_genes', label: 'Matched inputs', render: (row) => (row.matched_genes || []).join(', ') },
                { key: 'median_rho', label: 'Median rho', render: (row) => niceR(row.median_rho) },
                { key: 'strongest_rho', label: 'Strongest rho', render: (row) => niceR(row.strongest_rho) },
                { key: 'fdr_supported_gene_count', label: 'FDR ≤ 0.10' },
                { key: 'fda_status', label: 'FDA', render: (row) => <FdaStatusCell result={result} drug={row.drug_name} /> },
              ]}
              empty={`No drug met the shared sensitivity threshold in ${sensitivity.ccle_subtype || 'All'} CCLE lines.`}
            />
          </>
        ) : (
          <div className="empty-visual">{sensitivity?.unavailable_reason || 'Shared CCLE sensitivity is unavailable.'}</div>
        )}
      </Section>
      <Section id="evidence-drug-targets" title="Drugs with Multiple Input Targets" eyebrow="DGIdb interactions and PRISM annotated targets" scope={REFERENCE_SCOPE}>
        <InfoNotice label="About this analysis">
          These drugs have interaction annotations for at least {niceCount(targets?.minimum_target_gene_count)} distinct inputs. They are not ranked as patient treatment recommendations.
        </InfoNotice>
        <DataTable
          rows={targets?.results || []}
          columns={[
            { key: 'drug_name', label: 'Drug' },
            { key: 'target_gene_count', label: 'Input targets' },
            { key: 'matched_genes', label: 'Matched inputs', render: (row) => (row.matched_genes || []).join(', ') },
            { key: 'interaction_types', label: 'Interaction types', render: (row) => (row.interaction_types || []).join(', ') || 'unspecified' },
            { key: 'fda_status', label: 'FDA', render: (row) => <FdaStatusCell result={result} drug={row.drug_name} /> },
            { key: 'anti_neoplastic', label: 'Antineoplastic', render: (row) => row.anti_neoplastic ? 'Yes' : 'No' },
          ]}
          empty={`No drug has direct-target annotations for at least ${niceCount(targets?.minimum_target_gene_count)} resolved inputs.`}
        />
      </Section>
    </WorkspaceBlock>
  );
}

function GeneSetSurvivalWorkspace({ payload }) {
  if (!payload) return null;
  const request = payload.request || {};
  const counts = payload.cache_counts || {};
  return (
    <WorkspaceBlock id="evidence-query-survival" title="Survival analysis by query target" eyebrow="Independent median-split analyses · same method as single-target survival" scope={[patientAnalysisScope(payload), 'Sample size reported per target']}>
      <div className="summary-strip">
        <Stat label="Cohort" value={`${(request.datasets || []).join(' + ')} · ${request.subtype || 'All'}`} />
        <Stat label="Endpoint" value={request.survival_endpoint || 'OS'} />
        <Stat label="Evaluable queries" value={`${payload.tested_count}/${payload.requested_count}`} />
        <Stat label="Precomputed / cached / new" value={`${counts.precomputed || 0} / ${counts.cached || 0} / ${counts.computed || 0}`} />
      </div>
      <InfoNotice label="About query-target survival">
        <p>{payload.interpretation}</p>
        <p>Select a query gene to open and automatically run its single-target result in a new tab with the same dataset, subtype, TP53/stage filters, molecular basis and endpoint. Single-target p-values and HRs match this table; this table’s FDR is specific to the queried set.</p>
      </InfoNotice>
      <PaginatedDataTable rows={payload.results || []} columns={[
        { key: 'gene', label: 'Query target', render: (row) => <a href={singleTargetSurvivalHref(row)} target="_blank" rel="noopener noreferrer" title={`Open ${row.gene} single-target results with the same survival context`}>{row.gene} ↗</a> },
        { key: 'sample_count', label: 'n / events', render: (row) => `${niceCount(row.sample_count)} / ${niceCount(row.event_count)}` },
        { key: 'high_group_n', label: 'High n (events)', render: (row) => `${niceCount(row.high_group_n)} (${niceCount(row.high_group_events)})` },
        { key: 'low_group_n', label: 'Low n (events)', render: (row) => `${niceCount(row.low_group_n)} (${niceCount(row.low_group_events)})` },
        { key: 'hazard_ratio', label: 'HR: High vs Low', render: (row) => niceR(row.hazard_ratio) },
        { key: 'hazard_ratio_ci', label: '95% CI', render: (row) => (row.hazard_ratio_ci || []).map(niceR).join(' – ') },
        { key: 'log_rank_p_value', label: 'Log-rank p', render: (row) => niceP(row.log_rank_p_value) },
        { key: 'fdr', label: 'Query-set FDR', render: (row) => niceP(row.fdr) },
        { key: 'status', label: 'Interpretation', render: survivalRowInterpretation },
        { key: 'warnings', label: 'Limitations', render: (row) => <details><summary>Details</summary><p>{row.reason || (row.warnings || []).join(' ')}</p><p>Median threshold: {niceR(row.threshold)}. Cache: {row.cache_status || 'not evaluable'}.</p></details> },
      ]} empty="No query-target survival rows were returned." />
    </WorkspaceBlock>
  );
}

function GeneSetWorkspace({ result, onSummaryNavigate, loading }) {
  const payload = result?.geneSet;
  if (!payload) return null;
  const resolution = payload.target_resolution || {};
  const cohort = payload.cohort_definition || {};
  return (
    <div className="results-stack">
      <ResultSummary result={result} onNavigate={onSummaryNavigate} loading={loading} />
      <div className="summary-strip">
        <Stat label="Requested" value={niceCount((resolution.requested_items || []).length)} />
        <Stat label="Resolved" value={niceCount((resolution.resolved_items || []).length)} />
        <Stat label="Dataset" value={cohort.dataset || 'NA'} />
        <Stat label="Patient subtype" value={cohort.subtype || 'All'} />
        <Stat label="Molecular basis" value={cohort.target_modality === 'protein_expression' ? 'Protein abundance' : 'Gene expression'} />
      </div>
      <ResultDisclosureTools />
      <Section title="Resolved Molecular Set" eyebrow="One joint analysis, no per-gene tabs" scope={patientAnalysisScope(payload)}>
      {(payload.warnings || []).length ? (
        <WarningNotice label="Target-set analysis warnings">
          {payload.warnings.map((warning) => <p key={warning}>{warning}</p>)}
        </WarningNotice>
      ) : null}
        <div className="gene-set-chip-row">
          {(resolution.resolved_items || []).map((name) => <Pill tone="neutral" key={name}>{name}</Pill>)}
        </div>
        {(resolution.missing_items || []).length ? (
          <p className="scatter-view-note">Not found in this matrix: {resolution.missing_items.join(', ')}</p>
        ) : null}
        <InfoNotice label="About this analysis">
          Interaction evidence by source provides input-only and one-hop partner networks, including shared partners. Source records are kept separate from expression similarity. Shared ChIP-Atlas tables remain available under Similar Measured Features.
        </InfoNotice>
      </Section>
      <GeneSetInputInteractionWorkspace result={result} />
      <GeneSetSurvivalWorkspace payload={payload.survival} />
      <InputTargetEvidence result={result} targets={resolution.resolved_items || []} />
      <GeneSetSimilarityWorkspace result={result} />
      <GeneSetPathwayWorkspace result={result} />
      <GeneSetDrugWorkspace result={result} />
    </div>
  );
}

function InputTargetEvidence({ result, targets }) {
  const hasSurvivalTable = Boolean(result.geneSet?.survival);
  const annotations = result.evidenceAnnotationError ? null : result.evidenceAnnotations;
  const request = annotations?.request || {};
  const prognosisRows = (annotations?.genes || [])
    .filter((row) => targets.includes(row.gene_symbol))
    .flatMap((row) => (row.prognosis?.dataset_results || []).map((item) => ({ ...item, gene: row.gene_symbol })));
  return (
      <Section id="evidence-prognosis" title="Input Target Evidence" scope={hasSurvivalTable ? REFERENCE_SCOPE : [patientAnalysisScope(annotations), REFERENCE_SCOPE]} eyebrow={hasSurvivalTable ? 'Drug relevance and FDA-verified drug links; survival is shown above' : 'Exploratory prognosis, drug relevance, and FDA-verified drug links'}>
        <InfoNotice label="About this analysis">
          Prognosis is an unadjusted dataset-specific median-split screen, not a validated biomarker claim. FDA verification uses exact normalized Drugs@FDA names; “Not verified” means unknown rather than confirmed unapproved.
        </InfoNotice>
        {!annotations ? <WarningNotice label="Evidence annotation warnings">{result.evidenceAnnotationError || 'Clinical-context annotations are unavailable for this result.'}</WarningNotice> : null}
        {(annotations?.warnings || []).length ? (
          <WarningNotice label="Evidence annotation warnings">
            {annotations.warnings.map((warning) => <p key={warning}>{warning}</p>)}
          </WarningNotice>
        ) : null}
        <PaginatedDataTable
          rows={annotations ? targets.map((gene) => ({ gene })) : []}
          columns={[
            { key: 'gene', label: 'Target' },
            ...(!hasSurvivalTable ? [{ key: 'prognosis', label: 'Prognosis', render: (row) => <PrognosisCell result={result} gene={row.gene} /> }] : []),
            { key: 'drug_relevance', label: 'Drug relevance', render: (row) => <DrugRelevanceCell result={result} gene={row.gene} /> },
            { key: 'fda_drugs', label: 'FDA-verified drugs', render: (row) => <GeneFdaDrugCell result={result} gene={row.gene} /> },
          ]}
          empty="No resolved input targets are available for annotation."
        />
        {!hasSurvivalTable && prognosisRows.length ? (
          <details>
            <summary>Prognostic evidence · {(request.datasets || []).join(' + ')} · {request.subtype || 'All'} · {request.survival_endpoint || 'Survival'}</summary>
            <DataTable
              rows={prognosisRows}
              columns={[
                { key: 'gene', label: 'Target' },
                { key: 'dataset', label: 'Dataset' },
                { key: 'status', label: 'Status' },
                { key: 'sample_count', label: 'n' },
                { key: 'hazard_ratio', label: 'HR', render: (row) => niceR(row.hazard_ratio) },
                { key: 'hazard_ratio_ci', label: '95% CI', render: (row) => (row.hazard_ratio_ci || []).map(niceR).join(' – ') || 'NA' },
                { key: 'p_value', label: 'P', render: (row) => niceP(row.p_value) },
                { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
                { key: 'limitation', label: 'Limitation' },
              ]}
            />
          </details>
        ) : null}
      </Section>
  );
}

function SurvivalChart({ survival }) {
  const curves = survival?.result?.curves || [];
  const width = 760;
  const height = 350;
  const left = 78;
  const right = width - 24;
  const top = 26;
  const bottom = height - 64;
  const maxTime = Math.max(1, ...curves.flatMap((curve) => (curve.points || []).map((point) => Number(point.time) || 0)));
  const endpoint = survival?.method?.survival_endpoint || survival?.request?.survival_endpoint;
  const endpointLabel = survivalEndpointLabel(endpoint);
  const xTicks = Array.from({ length: 5 }, (_, index) => (maxTime * index) / 4);
  const yTicks = [0, 0.25, 0.5, 0.75, 1];
  if (!curves.length) return <div className="empty-visual">Median-split survival curve is not available for this query.</div>;

  function xScale(value) {
    return left + ((Number(value) || 0) / maxTime) * (right - left);
  }

  function yScale(value) {
    return bottom - Math.max(0, Math.min(1, Number(value) || 0)) * (bottom - top);
  }

  return (
    <div className="visual-shell">
      <svg viewBox={`0 0 ${width} ${height}`} className="chart-svg" role="img" aria-label="Median split survival plot">
        {xTicks.map((tick) => (
          <g key={`survival-x-${tick}`}>
            <line x1={xScale(tick)} y1={top} x2={xScale(tick)} y2={bottom} className="chart-grid-line" />
            <text x={xScale(tick)} y={bottom + 22} className="chart-axis-text" textAnchor="middle">
              {niceR(tick)}
            </text>
          </g>
        ))}
        {yTicks.map((tick) => (
          <g key={`survival-y-${tick}`}>
            <line x1={left} y1={yScale(tick)} x2={right} y2={yScale(tick)} className="chart-grid-line" />
            <text x={left - 12} y={yScale(tick) + 4} className="chart-axis-text" textAnchor="end">
              {tick.toFixed(2)}
            </text>
          </g>
        ))}
        <line x1={left} y1={bottom} x2={right} y2={bottom} className="axis-line" />
        <line x1={left} y1={top} x2={left} y2={bottom} className="axis-line" />
        <text x={(left + right) / 2} y={height - 10} className="chart-axis-label" textAnchor="middle">
          {endpointLabel} time (months)
        </text>
        <text
          x="18"
          y={(top + bottom) / 2}
          className="chart-axis-label"
          textAnchor="middle"
          transform={`rotate(-90 18 ${(top + bottom) / 2})`}
        >
          {endpointLabel} probability
        </text>
        {curves.map((curve, index) => {
          const color = index === 0 ? '#b4532a' : '#1d6476';
          const points = curve.points || [];
          const curveLabel = curve.label === 'High'
            ? 'High target score'
            : curve.label === 'Low'
              ? 'Low target score'
              : curve.label || `Group ${index + 1}`;
          const path = points
            .map((point, pointIndex) => `${pointIndex === 0 ? 'M' : 'L'} ${xScale(point.time)} ${yScale(point.survival_probability)}`)
            .join(' ');
          return (
            <g key={curve.label || index}>
              <path d={path} fill="none" stroke={color} strokeWidth="3.25" />
              <circle cx={right - 112} cy={34 + index * 20} r="5" fill={color} />
              <text x={right - 98} y={38 + index * 20} className="chart-label">
                {curveLabel}
              </text>
            </g>
          );
        })}
      </svg>
    </div>
  );
}

function StageDistributionChart({ stage }) {
  const groups = stage?.result?.groups || [];
  const width = Math.min(760, Math.max(460, 280 + groups.length * 120));
  const height = 390;
  const left = 72;
  const right = width - 24;
  const top = 26;
  const bottom = height - 78;
  const scoreLabel = targetScoreAxisLabel(stage?.method?.target_scoring);
  if (!groups.length) return <div className="empty-visual">Stage distribution is not available for this query.</div>;

  const summaries = groups.map((group) => {
    const q1 = Number.isFinite(Number(group.q1)) ? Number(group.q1) : Number(group.median) || 0;
    const q3 = Number.isFinite(Number(group.q3)) ? Number(group.q3) : Number(group.median) || 0;
    const median = Number.isFinite(Number(group.median)) ? Number(group.median) : (q1 + q3) / 2;
    const observedValues = (group.values || []).map(Number).filter(Number.isFinite).sort((a, b) => a - b);
    const iqr = q3 - q1;
    const lowerFence = q1 - 1.5 * iqr;
    const upperFence = q3 + 1.5 * iqr;
    const inliers = observedValues.filter((value) => value >= lowerFence && value <= upperFence);
    const lowerWhisker = inliers.length ? inliers[0] : Number(group.minimum ?? q1);
    const upperWhisker = inliers.length ? inliers[inliers.length - 1] : Number(group.maximum ?? q3);
    const outliers = observedValues.filter((value) => value < lowerWhisker || value > upperWhisker);
    return {
      ...group,
      q1,
      q3,
      median,
      lowerWhisker,
      upperWhisker,
      outliers,
    };
  });
  const plottedValues = summaries.flatMap((group) => [
    group.lowerWhisker,
    group.q1,
    group.median,
    group.q3,
    group.upperWhisker,
    ...group.outliers,
  ]);
  const [minValue, maxValue] = numericExtent(plottedValues, 0.08);
  const yTicks = Array.from({ length: 5 }, (_, index) => minValue + ((maxValue - minValue) * index) / 4);
  const slotWidth = (right - left) / summaries.length;
  const boxWidth = Math.min(64, Math.max(34, slotWidth * 0.36));

  function yScale(value) {
    return bottom - ((Number(value) - minValue) / (maxValue - minValue || 1)) * (bottom - top);
  }

  return (
    <div className="visual-shell stage-distribution-shell">
      <svg
        viewBox={`0 0 ${width} ${height}`}
        className="chart-svg stage-distribution-chart"
        style={{ maxWidth: `${width}px` }}
        role="img"
        aria-label="Tukey box plot of expression distribution by stage"
      >
        {yTicks.map((tick) => (
          <g key={tick}>
            <line x1={left} y1={yScale(tick)} x2={right} y2={yScale(tick)} className="chart-grid-line" />
            <text x={left - 10} y={yScale(tick) + 4} className="chart-axis-text" textAnchor="end">
              {niceR(tick)}
            </text>
          </g>
        ))}
        <line x1={left} y1={bottom} x2={right} y2={bottom} className="axis-line" />
        <line x1={left} y1={top} x2={left} y2={bottom} className="axis-line" />
        <text
          x="18"
          y={(top + bottom) / 2}
          className="chart-axis-label"
          textAnchor="middle"
          transform={`rotate(-90 18 ${(top + bottom) / 2})`}
        >
          {scoreLabel}
        </text>
        {summaries.map((group, index) => {
          const center = left + (index + 0.5) * slotWidth;
          const capWidth = boxWidth * 0.52;
          return (
            <g key={group.label || index}>
              <line x1={center} y1={yScale(group.lowerWhisker)} x2={center} y2={yScale(group.upperWhisker)} className="stage-box-whisker" />
              <line x1={center - capWidth / 2} y1={yScale(group.lowerWhisker)} x2={center + capWidth / 2} y2={yScale(group.lowerWhisker)} className="stage-box-cap" />
              <line x1={center - capWidth / 2} y1={yScale(group.upperWhisker)} x2={center + capWidth / 2} y2={yScale(group.upperWhisker)} className="stage-box-cap" />
              <rect
                x={center - boxWidth / 2}
                y={yScale(group.q3)}
                width={boxWidth}
                height={Math.max(8, yScale(group.q1) - yScale(group.q3))}
                rx="4"
                className="stage-box-fill"
              />
              <line
                x1={center - boxWidth / 2}
                y1={yScale(group.median)}
                x2={center + boxWidth / 2}
                y2={yScale(group.median)}
                className="stage-box-median"
              />
              {group.outliers.map((value, outlierIndex) => {
                const jitter = ((outlierIndex % 5) - 2) * 4;
                return (
                  <circle
                    key={`${group.label}-outlier-${outlierIndex}`}
                    cx={center + jitter}
                    cy={yScale(value)}
                    r="3.5"
                    className="stage-box-outlier"
                  >
                    <title>{`${group.label}: outlier=${niceR(value)}`}</title>
                  </circle>
                );
              })}
              <title>{`${group.label} · n=${niceCount(group.n)} · median=${niceR(group.median)} · Q1=${niceR(group.q1)} · Q3=${niceR(group.q3)} · Tukey whiskers=${niceR(group.lowerWhisker)}–${niceR(group.upperWhisker)}`}</title>
              <text x={center} y={bottom + 18} className="axis-tick" textAnchor="middle">
                {group.label || `G${index + 1}`}
              </text>
              <text x={center} y={bottom + 35} className="chart-caption stage-sample-count" textAnchor="middle">
                n={niceCount(group.n)}
              </text>
            </g>
          );
        })}
        <text x={(left + right) / 2} y={height - 10} className="chart-axis-label" textAnchor="middle">
          Clinical stage group
        </text>
      </svg>
      <div className="stage-boxplot-key">
        <span><i className="stage-key-box" />Box: Q1–Q3</span>
        <span><i className="stage-key-median" />Center line: median</span>
        <span><i className="stage-key-whisker" />Whiskers: 1.5×IQR</span>
        <span><i className="stage-key-outlier" />Points: outliers</span>
      </div>
    </div>
  );
}

function StageHeatmap({ stage }) {
  const groups = stage?.result?.groups || [];
  if (!groups.length) return <div className="empty-visual">Stage heatmap is waiting for stage groups from the API.</div>;
  const medians = groups.map((group) => Number(group.median)).filter(Number.isFinite);
  const min = Math.min(...medians);
  const max = Math.max(...medians);
  return (
    <div className="stage-heatmap" role="img" aria-label="Stage median target score heatmap">
      {groups.map((group) => {
        const median = Number(group.median);
        const intensity = Number.isFinite(median) ? (median - min) / (max - min || 1) : 0;
        const background = `rgba(180, 83, 42, ${0.18 + intensity * 0.62})`;
        return (
          <div className="stage-heatmap__cell" style={{ background }} key={group.label}>
            <span>{group.label}</span>
            <strong>{niceR(group.median)}</strong>
            <small>n={niceCount(group.n)}</small>
          </div>
        );
      })}
    </div>
  );
}

function SubtypeDistributionChart({ rows = [], targetScoring }) {
  const chartRows = rows
    .map((row) => {
      const lowerWhisker = hasFiniteMetric(row.p05) ? Number(row.p05) : Number(row.minimum);
      const upperWhisker = hasFiniteMetric(row.p95) ? Number(row.p95) : Number(row.maximum);
      if (![lowerWhisker, row.q1, row.median, row.q3, upperWhisker].every(hasFiniteMetric)) return null;
      return {
        ...row,
        lowerWhisker,
        upperWhisker,
        q1: Number(row.q1),
        median: Number(row.median),
        q3: Number(row.q3),
      };
    })
    .filter(Boolean);
  if (!chartRows.length) return <div className="empty-visual">Subtype distribution is not available for this query.</div>;
  const datasetOrder = ['TCGA', 'METABRIC', 'CCLE'];
  const subtypeOrder = DEFAULT_SUBTYPES.filter((subtype) => subtype !== 'All');
  const datasets = [...new Set(chartRows.map((row) => row.dataset))].sort(
    (a, b) => {
      const datasetA = datasetOrder.indexOf(a);
      const datasetB = datasetOrder.indexOf(b);
      return (datasetA === -1 ? 999 : datasetA) - (datasetB === -1 ? 999 : datasetB);
    },
  );
  const height = 285;
  const left = 72;
  const top = 24;
  const bottom = height - 68;
  const scoreLabel = targetScoreAxisLabel(targetScoring);

  return (
    <div className="subtype-distribution-grid">
      {datasets.map((dataset) => {
        const datasetRows = chartRows
          .filter((row) => row.dataset === dataset)
          .sort((a, b) => {
            const subtypeA = subtypeOrder.indexOf(a.subtype);
            const subtypeB = subtypeOrder.indexOf(b.subtype);
            if (subtypeA !== subtypeB) return (subtypeA === -1 ? 999 : subtypeA) - (subtypeB === -1 ? 999 : subtypeB);
            return String(a.subtype).localeCompare(String(b.subtype));
          });
        const width = Math.max(420, left + 36 + datasetRows.length * 78);
        const right = width - 18;
        const boxWidth = Math.max(24, Math.min(44, (right - left) / Math.max(datasetRows.length, 1) - 22));
        const datasetValues = datasetRows.flatMap((row) => [row.lowerWhisker, row.q1, row.median, row.q3, row.upperWhisker]);
        const minValue = Math.min(0, ...datasetValues);
        const maxValue = Math.max(1, ...datasetValues);
        const yScale = (value) => bottom - ((Number(value) - minValue) / (maxValue - minValue || 1)) * (bottom - top);
        const yTicks = [minValue, (minValue + maxValue) / 2, maxValue];
        const subtypePValue = datasetRows.find((row) => hasFiniteMetric(row.subtype_p_value))?.subtype_p_value;
        return (
          <div className="subtype-dataset-panel" key={dataset}>
            <h3>
              <span>{dataset}</span>
              {hasFiniteMetric(subtypePValue) ? <small>p={niceP(subtypePValue)}</small> : null}
            </h3>
            <svg viewBox={`0 0 ${width} ${height}`} className="chart-svg" role="img" aria-label={`Subtype distribution for ${dataset}`}>
              {yTicks.map((tick) => (
                <g key={`${dataset}-y-${tick}`}>
                  <line x1={left} y1={yScale(tick)} x2={right} y2={yScale(tick)} className="chart-grid-line" />
                  <text x={left - 10} y={yScale(tick) + 4} className="chart-axis-text" textAnchor="end">
                    {niceR(tick)}
                  </text>
                </g>
              ))}
              <line x1={left} y1={bottom} x2={right} y2={bottom} className="axis-line" />
              <line x1={left} y1={top} x2={left} y2={bottom} className="axis-line" />
              <text
                x="18"
                y={(top + bottom) / 2}
                className="chart-axis-label"
                textAnchor="middle"
                transform={`rotate(-90 18 ${(top + bottom) / 2})`}
              >
                {scoreLabel}
              </text>
              {datasetRows.map((row, index) => {
                const center = left + ((index + 0.5) / datasetRows.length) * (right - left);
                const q1 = Number(row.q1);
                const q3 = Number(row.q3);
                const median = Number(row.median);
                return (
                  <g key={`${dataset}-${row.subtype}`}>
                    <line x1={center} y1={yScale(row.lowerWhisker)} x2={center} y2={yScale(row.upperWhisker)} className="box-line" />
                    <rect x={center - boxWidth / 2} y={yScale(q3)} width={boxWidth} height={Math.max(7, yScale(q1) - yScale(q3))} className="box-fill" />
                    <line x1={center - boxWidth / 2} y1={yScale(median)} x2={center + boxWidth / 2} y2={yScale(median)} className="box-median" />
                    <title>{`${dataset} · ${row.subtype} · median=${niceR(row.median)} · Q1=${niceR(row.q1)} · Q3=${niceR(row.q3)} · n=${niceCount(row.n)} · subtype p=${niceP(row.subtype_p_value)}`}</title>
                    <text x={center} y={bottom + 17} className="axis-tick" textAnchor="middle">
                      {shortSubtypeLabel(row.subtype)}
                    </text>
                    <text x={center} y={bottom + 32} className="chart-caption" textAnchor="middle">
                      n={niceCount(row.n)}
                    </text>
                  </g>
                );
              })}
              <text x={(left + right) / 2} y={height - 8} className="chart-axis-label" textAnchor="middle">
                Molecular subtype
              </text>
            </svg>
          </div>
        );
      })}
    </div>
  );
}

function PhenotypeWorkspace({
  result,
  state,
  setState,
  subtypes,
  survivalEndpoints,
  stageFeatures,
  stageValueOptions,
  stageValueLoading,
  phenotypeLoading,
  refreshPhenotype,
}) {
  const survival = result?.survival;
  const stage = result?.stage;
  return (
    <WorkspaceBlock id="evidence-phenotype" title="Phenotype" eyebrow="Patient context" scope={[`Stage: ${patientAnalysisScope(stage)}`, `Survival: ${patientAnalysisScope(survival)}`]}>
      <AnalysisControls
        state={state}
        setState={setState}
        subtypes={subtypes}
        survivalEndpoints={survivalEndpoints}
        stageFeatures={stageFeatures}
        stageValueOptions={stageValueOptions}
        stageValueLoading={stageValueLoading}
        loading={phenotypeLoading}
        runAnalysis={refreshPhenotype}
        buttonLabel="Update phenotype"
        loadingLabel="Updating..."
      />
      <div className="phenotype-grid">
        <Section
          title="Expression by Stage"
          scope={patientAnalysisScope(stage)}
          eyebrow={stage?.method?.stage_feature || 'stage'}
          confidence={stage?.result?.confidence}
          action={stage?.result?.p_value !== undefined ? <span className="row-count">p={niceP(stage.result.p_value)}</span> : null}
        >
          {result.stageError ? <WarningNotice label="Stage analysis warnings">{result.stageError}</WarningNotice> : null}
          <StageDistributionChart stage={stage} />
          <StageHeatmap stage={stage} />
          <DataTable
            rows={stage?.result?.groups || []}
            columns={[
              { key: 'label', label: 'Stage' },
              { key: 'n', label: 'n', render: (row) => niceCount(row.n) },
              { key: 'median', label: 'Median', render: (row) => niceR(row.median) },
              { key: 'q1', label: 'Q1', render: (row) => niceR(row.q1) },
              { key: 'q3', label: 'Q3', render: (row) => niceR(row.q3) },
            ]}
            empty="Stage result is unavailable or returned no retained groups."
          />
        </Section>
        <Section
          title="Median Split Survival"
          scope={patientAnalysisScope(survival)}
          eyebrow={survival?.method?.survival_endpoint || 'survival'}
          confidence={survival?.result?.confidence}
          action={survival?.result?.log_rank_p_value !== undefined ? <span className="row-count">log-rank p={niceP(survival.result.log_rank_p_value)}</span> : null}
        >
          {result.survivalError ? <WarningNotice label="Survival analysis warnings">{result.survivalError}</WarningNotice> : null}
          <SurvivalChart survival={survival} />
          <div className="mini-stat-grid">
            <Stat label="Threshold" value={niceR(survival?.result?.threshold)} />
            <Stat label="High group" value={`n=${niceCount(survival?.result?.high_group_n)}, events=${niceCount(survival?.result?.high_group_events)}`} />
            <Stat label="Low group" value={`n=${niceCount(survival?.result?.low_group_n)}, events=${niceCount(survival?.result?.low_group_events)}`} />
            <Stat label="Hazard ratio" value={niceR(survival?.result?.hazard_ratio)} />
          </div>
          <DataTable
            rows={survival?.cohort_definition?.analysis_dataset_breakdown || []}
            columns={[
              { key: 'dataset', label: 'Dataset' },
              { key: 'sample_count', label: 'n', render: (row) => niceCount(row.sample_count) },
              { key: 'event_count', label: 'Events', render: (row) => niceCount(row.event_count) },
              { key: 'group_counts', label: 'High/Low', render: (row) => formatCountMap(row.group_counts) },
            ]}
            empty="Survival provenance is unavailable for this query."
          />
        </Section>
      </div>
      <SubtypeSummary result={result} />
    </WorkspaceBlock>
  );
}

function SubtypeSummary({ result }) {
  const patientSummary = result?.correlation?.statistics?.patient_target_subtype_summary || {};
  const ccleSummary = result?.correlation?.statistics?.ccle_target_subtype_summary || {};
  const patientRows = Object.entries(patientSummary).flatMap(([dataset, values]) =>
    Object.entries(values || {}).map(([subtype, item]) => ({
      dataset,
      subtype,
      n: item.n,
      mean_target_score: item.mean_target_score,
      median: item.median,
      q1: item.q1,
      q3: item.q3,
      p05: item.p05,
      p95: item.p95,
      minimum: item.minimum,
      maximum: item.maximum,
      subtype_p_value: item.subtype_p_value,
      subtype_test: item.subtype_test,
      subtype_test_group_count: item.subtype_test_group_count,
    })),
  );
  const ccleRows = Object.entries(ccleSummary || {}).map(([subtype, item]) => ({
    dataset: 'CCLE',
    subtype,
    n: item.n,
    mean_target_score: item.mean_target_score,
    median: item.median,
    q1: item.q1,
    q3: item.q3,
    p05: item.p05,
    p95: item.p95,
    minimum: item.minimum,
    maximum: item.maximum,
    subtype_p_value: item.subtype_p_value,
    subtype_test: item.subtype_test,
    subtype_test_group_count: item.subtype_test_group_count,
  }));
  const rows = [...patientRows, ...ccleRows];
  if (!rows.length) return null;
  return (
    <Section title="Subtype Signal" eyebrow="Context">
      <SubtypeDistributionChart rows={rows} targetScoring={result?.correlation?.method?.target_scoring} />
      <DataTable
        rows={rows}
        columns={[
          { key: 'dataset', label: 'Dataset' },
          { key: 'subtype', label: 'Subtype' },
          { key: 'n', label: 'n', render: (row) => niceCount(row.n) },
          { key: 'median', label: 'Median', render: (row) => niceR(row.median) },
          { key: 'q1', label: 'Q1', render: (row) => niceR(row.q1) },
          { key: 'q3', label: 'Q3', render: (row) => niceR(row.q3) },
          { key: 'mean_target_score', label: 'Mean score', render: (row) => niceR(row.mean_target_score) },
          { key: 'subtype_p_value', label: 'Subtype p', render: (row) => niceP(row.subtype_p_value) },
        ]}
      />
    </Section>
  );
}

function GeneEvidence({ result, state }) {
  const rows = mergeDirections(result?.correlation?.result?.gene_gene, state.fdrFilter, state.supportFilter);
  const targetLabel = state.targetModality === 'protein_expression' ? 'Patient protein z-scores' : 'Patient expression';
  const title = state.targetModality === 'protein_expression' ? 'Protein Correlations' : 'Gene Correlations';
  return (
    <Section
      title={title}
      eyebrow={targetLabel}
      confidence={result?.correlation?.result?.gene_gene?.confidence}
      action={<span className="row-count">{rows.length} rows</span>}
    >
      <PaginatedDataTable
        rows={rows}
        columns={[
          { key: 'name', label: 'Gene' },
          { key: 'direction', label: 'Direction', render: (row) => <Pill tone={row.r < 0 ? 'teal' : 'orange'}>{row.direction}</Pill> },
          { key: 'r', label: 'Effect', render: (row) => <EffectCell value={row.r} /> },
          { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
          { key: 'n', label: 'n', render: (row) => niceCount(row.n) },
          { key: 'support', label: 'Support', render: (row) => <SupportCell row={row} /> },
          { key: 'interaction_tier', label: 'Annotation', render: (row) => row.interaction_tier || 'none' },
          { key: 'prognosis', label: 'Prognosis', render: (row) => <PrognosisCell result={result} gene={row.name} /> },
          { key: 'drug_relevance', label: 'Drug relevance', render: (row) => <DrugRelevanceCell result={result} gene={row.name} /> },
          { key: 'fda_drugs', label: 'FDA-verified drugs', render: (row) => <GeneFdaDrugCell result={result} gene={row.name} /> },
        ]}
      />
    </Section>
  );
}

function CorrelationThresholdLists({ result, state }) {
  const block = result?.correlation?.result?.gene_gene;
  const ccleBlock = result?.correlation?.result?.ccle_gene_gene;
  const thresholded = result?.correlation?.result?.thresholded_targets;
  const ccleThresholded = result?.correlation?.result?.ccle_thresholded_targets;
  const cclePayloadReturned = ccleBlock !== undefined && ccleThresholded !== undefined;
  const [direction, setDirection] = useState('positive');
  const [scatterState, setScatterState] = useState({
    row: null,
    payload: null,
    loading: false,
    error: '',
  });
  const thresholdLabel = niceR(thresholded?.r_threshold ?? 0.3);
  const request = result?.correlation?.request || {};
  const patientRows = (
    direction === 'positive'
      ? thresholded?.positive || positiveRows(block, state, Number(thresholdLabel))
      : thresholded?.negative || negativeRows(block, state, -Number(thresholdLabel))
  ).filter((row) => rowMatchesFilters(row, state.fdrFilter, state.supportFilter));
  const ccleSupportFilter = 'all';
  const ccleRows = (
    direction === 'positive'
      ? ccleThresholded?.positive || positiveRows(ccleBlock, { ...state, supportFilter: ccleSupportFilter }, Number(thresholdLabel))
      : ccleThresholded?.negative || negativeRows(ccleBlock, { ...state, supportFilter: ccleSupportFilter }, -Number(thresholdLabel))
  ).filter((row) => rowMatchesFilters(row, state.fdrFilter, ccleSupportFilter));
  const patientCount = direction === 'positive'
    ? thresholded?.positive_count ?? patientRows.length
    : thresholded?.negative_count ?? patientRows.length;
  const ccleCount = direction === 'positive'
    ? ccleThresholded?.positive_count ?? ccleRows.length
    : ccleThresholded?.negative_count ?? ccleRows.length;
  const patientDatasetLabel = (
    result?.correlation?.cohort_definition?.contributing_patient_datasets || request.datasets || []
  ).join(' + ') || 'Patient cohort';
  const ccleSubtype = result?.correlation?.cohort_definition?.ccle_subtype || 'All';
  const directionLabel = direction === 'positive' ? 'Positive' : 'Negative';

  async function openScatter(row) {
    setScatterState({ row, payload: null, loading: true, error: '' });
    try {
      const payload = await apiPost('/api/v1/analyze/correlation-scatter', {
        datasets: request.datasets || state.datasets,
        subtype: request.subtype || state.subtype,
        mutation_filters: request.mutation_filters || state.mutationFilters || {},
        stage_filters: request.stage_filters || state.stageFilters || {},
        target_type: request.target_type || 'gene',
        target_items: request.target_items || [result?.gene].filter(Boolean),
        target_modality: request.target_modality || state.targetModality,
        feature_name: row.name,
        correlation_method: request.correlation_method || state.method,
        stage_feature: request.stage_feature || state.stageFeature,
      });
      setScatterState({ row, payload, loading: false, error: '' });
    } catch (scatterError) {
      setScatterState({
        row,
        payload: null,
        loading: false,
        error: scatterError.message || 'Scatterplot lookup failed.',
      });
    }
  }

  const patientColumns = [
    {
      key: 'name',
      label: 'Gene',
      render: (row) => (
        <button type="button" className="table-link-button" onClick={() => openScatter(row)}>
          {row.name}
        </button>
      ),
    },
    { key: 'r', label: 'r', render: (row) => <EffectCell value={row.r} /> },
    { key: 'fdr', label: 'FDR', render: (row) => row.is_self_correlation ? 'Reference' : niceP(row.fdr) },
    { key: 'n', label: 'n', render: (row) => niceCount(row.n) },
    { key: 'support', label: 'Support', render: (row) => <SupportCell row={row} /> },
  ];
  const ccleColumns = [
    { key: 'name', label: 'Gene' },
    { key: 'r', label: 'r', render: (row) => <EffectCell value={row.r} /> },
    { key: 'fdr', label: 'FDR', render: (row) => row.is_self_correlation ? 'Reference' : niceP(row.fdr) },
    { key: 'n', label: 'n', render: (row) => niceCount(row.n) },
  ];
  return (
    <Section
      title="Correlation Lists"
      scope={[patientAnalysisScope(result.correlation), cellAnalysisScope(result.correlation)]}
      eyebrow={`|r| >= ${thresholdLabel}`}
      confidence={block?.confidence}
      action={
        <span className="row-count">
          {niceCount(patientCount)} patient / {cclePayloadReturned ? `${niceCount(ccleCount)} CCLE` : 'CCLE unavailable'}
        </span>
      }
    >
      <div className="correlation-list-toolbar">
        <div className="scatter-view-toggle" role="group" aria-label="Correlation direction">
          <button
            type="button"
            className={direction === 'positive' ? 'active' : ''}
            aria-pressed={direction === 'positive'}
            onClick={() => setDirection('positive')}
          >
            Positive correlation
          </button>
          <button
            type="button"
            className={direction === 'negative' ? 'active' : ''}
            aria-pressed={direction === 'negative'}
            onClick={() => setDirection('negative')}
          >
            Negative correlation
          </button>
        </div>
        <InfoNotice label="About this analysis">
          {directionLabel} genes meeting |r| ≥ {thresholdLabel}. Patient and CCLE correlations use the same {request.correlation_method || state.method} method, but represent independent cohorts. CCLE uses the {ccleSubtype} heuristic subtype context; replication filtering applies only to patient results.
        </InfoNotice>
      </div>
      <div className="split-tables">
        <div className="subtable-block">
          <span className="subtable-title">
            {patientDatasetLabel} patient cohort · {niceCount(patientRows.length)} shown
          </span>
          <PaginatedDataTable
            rows={patientRows}
            columns={patientColumns}
            empty={`No ${direction} patient genes meet the current threshold and filters.`}
          />
        </div>
        <div className="subtable-block">
          <span className="subtable-title">
            CCLE ({ccleSubtype}) cell lines · {cclePayloadReturned ? `${niceCount(ccleRows.length)} shown` : 'backend update required'}
          </span>
          <PaginatedDataTable
            rows={ccleRows}
            columns={ccleColumns}
            empty={request.target_modality === 'protein_expression'
              ? 'CCLE gene correlation is unavailable for protein-expression targets.'
              : !cclePayloadReturned
                ? 'The current backend did not return a CCLE gene-correlation payload. Restart the backend and rerun this search.'
              : `No ${direction} CCLE genes meet the current threshold and filters.`}
          />
        </div>
      </div>
      <CorrelationScatterModal scatterState={scatterState} onClose={() => setScatterState({ row: null, payload: null, loading: false, error: '' })} />
    </Section>
  );
}

function normalizeHeatmapPayload(payload) {
  if (!payload) return { x: [], y: [], z: [], rows: [] };
  if (Array.isArray(payload.rows)) {
    if (payload.rows.some((row) => Array.isArray(row.cells))) {
      const rows = payload.rows;
      const x = (payload.stages || [
        ...new Set(rows.flatMap((row) => (row.cells || []).map((cell) => cell.stage).filter(Boolean))),
      ]).filter(Boolean);
      const y = rows.map((row) => row.target || row.feature || row.gene).filter(Boolean);
      const z = rows.map((row) =>
        x.map((stage) => {
          const cell = (row.cells || []).find((item) => item.stage === stage);
          return cell?.r ?? null;
        }),
      );
      const flatRows = rows.flatMap((row) =>
        (row.cells || []).map((cell) => ({
          target: row.target,
          feature: row.target,
          stage: cell.stage,
          value: cell.r,
          r: cell.r,
          p_value: cell.p_value,
          fdr: cell.fdr,
          n: cell.n,
          support_note: cell.support_note,
        })),
      );
      return { x, y, z, rows: flatRows, warnings: payload.warnings || [] };
    }
    const rows = payload.rows;
    const x = [...new Set(rows.map((row) => row.stage || row.stage_label || row.group || row.x).filter(Boolean))];
    const y = [...new Set(rows.map((row) => row.feature || row.metric || row.gene || row.y || 'r').filter(Boolean))];
    const z = y.map((label) =>
      x.map((stage) => {
        const row = rows.find(
          (item) =>
            (item.stage || item.stage_label || item.group || item.x) === stage &&
            (item.feature || item.metric || item.gene || item.y || 'r') === label,
        );
        return Number(row?.r ?? row?.value ?? row?.correlation ?? 0);
      }),
    );
    return { x, y, z, rows };
  }
  return {
    x: payload.x || payload.columns || [],
    y: payload.y || payload.index || [],
    z: payload.z || payload.values || [],
    rows: payload.rows || [],
    warnings: payload.warnings || [],
  };
}

function CorrelationHeatmap({ result }) {
  const heatmap = normalizeHeatmapPayload(result?.correlation?.statistics?.stage_correlation_heatmap);
  const hasMatrix = heatmap.x.length && heatmap.y.length && heatmap.z.length;
  if (!hasMatrix) {
    return (
      <Section title="Stage Heatmap" eyebrow="Correlation statistics" scope={patientAnalysisScope(result.correlation)}>
        <DataTable
          rows={heatmap.rows}
          columns={[
            { key: 'stage', label: 'Stage', render: (row) => row.stage || row.stage_label || row.group || row.x || 'NA' },
            { key: 'feature', label: 'Feature', render: (row) => row.feature || row.metric || row.gene || row.y || 'r' },
            { key: 'value', label: 'Value', render: (row) => niceR(row.value ?? row.r ?? row.correlation) },
          ]}
          empty="No stage_correlation_heatmap payload is available; correlation rows remain table-only for this query."
        />
      </Section>
    );
  }
  const rankedRows = heatmap.y
    .map((label, index) => ({
      label,
      index,
      score: Math.max(
        0,
        ...(heatmap.z[index] || [])
          .map(heatmapCorrelationValue)
          .filter((value) => value !== null)
          .map(Math.abs),
      ),
    }))
    .sort((a, b) => b.score - a.score)
    .slice(0, MAX_HEATMAP_ROWS);
  const visibleY = rankedRows.map((row) => row.label);
  const visibleZ = rankedRows.map((row) => heatmap.z[row.index] || []);
  const multiGeneSummary = heatmap.x.map((stage, columnIndex) => {
    const values = heatmap.z
      .map((row) => heatmapCorrelationValue(row?.[columnIndex]))
      .filter((value) => value !== null);
    return {
      stage,
      geneCount: values.length,
      score: values.length
        ? values.reduce((sum, value) => sum + Math.abs(value), 0) / values.length
        : null,
    };
  });
  const flat = visibleZ
    .flat()
    .map(heatmapCorrelationValue)
    .filter((value) => value !== null);
  const cellWidth = 118;
  const cellHeight = 24;
  const summaryRowHeight = 30;
  const summaryGap = 8;
  const left = 176;
  const top = 68;
  const featureTop = top + summaryRowHeight + summaryGap;
  const legendX = left + heatmap.x.length * cellWidth + 24;
  const legendWidth = 144;
  const legendHeight = Math.max(64, Math.min(128, visibleY.length * cellHeight));
  const legendTotalHeight = legendHeight + 42 + heatmap.x.length * 22;
  const bodyHeight = Math.max(
    summaryRowHeight + summaryGap + visibleY.length * cellHeight,
    legendTotalHeight,
  );
  const width = legendX + legendWidth + 12;
  const height = top + bodyHeight + 30;
  const omittedRows = Math.max(0, heatmap.y.length - visibleY.length);
  return (
    <Section title="Stage Heatmap" eyebrow="Correlation statistics" scope={patientAnalysisScope(result.correlation)}>
      {heatmap.warnings?.length ? (
        <WarningNotice label="Stage heatmap warnings">
          {heatmap.warnings.map((warning) => (
            <p key={warning}>{warning}</p>
          ))}
        </WarningNotice>
      ) : null}
      <div className="plot-shell plot-shell--scrollable">
        <svg className="chart-svg" width={width} height={height} role="img" aria-label="Stage correlation heatmap">
          <text
            className="chart-axis-label"
            x={left + (heatmap.x.length * cellWidth) / 2}
            y={16}
            textAnchor="middle"
          >
            Clinical stage group
          </text>
          {heatmap.x.map((stage, columnIndex) => (
            <g key={stage}>
              <text
                className="chart-axis-text"
                x={left + columnIndex * cellWidth + cellWidth / 2}
                y={43}
                textAnchor="middle"
              >
                {stage}
              </text>
              <rect
                x={left + columnIndex * cellWidth + 8}
                y={50}
                width={cellWidth - 16}
                height="5"
                rx="2.5"
                fill={stageCategoryColor(stage)}
              >
                <title>{`${stage} category color`}</title>
              </rect>
            </g>
          ))}
          <text
            className="chart-axis-label"
            x="18"
            y={top + bodyHeight / 2}
            textAnchor="middle"
            transform={`rotate(-90 18 ${top + bodyHeight / 2})`}
          >
            Summary / correlated feature
          </text>
          <g transform={`translate(0 ${top})`}>
            <text
              className="chart-axis-text chart-axis-text--row"
              x={left - 10}
              y={summaryRowHeight / 2 + 4}
              textAnchor="end"
            >
              Multi-gene score
              <title>Mean absolute stage-specific correlation across all retained heatmap genes.</title>
            </text>
            {multiGeneSummary.map(({ stage, score, geneCount }, columnIndex) => {
              const hasScore = Number.isFinite(score);
              return (
                <g key={`multi-gene-${stage}`}>
                  <rect
                    x={left + columnIndex * cellWidth + 2}
                    y={1}
                    width={cellWidth - 4}
                    height={summaryRowHeight - 2}
                    rx="5"
                    fill={stageCategoryColor(stage)}
                    stroke="#ffffff"
                    strokeWidth="1.2"
                  >
                    <title>
                      {`${stage} · multi-gene score=${hasScore ? score.toFixed(3) : 'NA'} · mean |r| across ${niceCount(geneCount)} retained heatmap genes`}
                    </title>
                  </rect>
                  <text
                    className="chart-cell-text"
                    x={left + columnIndex * cellWidth + cellWidth / 2}
                    y={summaryRowHeight / 2 + 4}
                    textAnchor="middle"
                  >
                    {hasScore ? score.toFixed(3) : 'NA'}
                  </text>
                </g>
              );
            })}
          </g>
          <line
            className="chart-grid-line"
            x1={left}
            x2={left + heatmap.x.length * cellWidth}
            y1={featureTop - summaryGap / 2}
            y2={featureTop - summaryGap / 2}
          />
          {visibleY.map((rowLabel, rowIndex) => (
            <g key={rowLabel} transform={`translate(0 ${featureTop + rowIndex * cellHeight})`}>
              <text className="chart-axis-text chart-axis-text--row" x={left - 10} y={cellHeight / 2 + 4} textAnchor="end">
                {rowLabel}
              </text>
              {heatmap.x.map((stage, columnIndex) => {
                const displayValue = heatmapCorrelationValue(visibleZ[rowIndex]?.[columnIndex]);
                return (
                  <g key={`${rowLabel}-${stage}`}>
                    <rect
                      x={left + columnIndex * cellWidth + 2}
                      y={2}
                      width={cellWidth - 4}
                      height={cellHeight - 4}
                      rx="4"
                      fill={correlationColor(displayValue)}
                    >
                      <title>{`${rowLabel} · ${stage} · r=${displayValue === null ? 'NA' : niceR(displayValue)}`}</title>
                    </rect>
                    <text
                      className="chart-cell-text"
                      x={left + columnIndex * cellWidth + cellWidth / 2}
                      y={cellHeight / 2 + 4}
                      textAnchor="middle"
                    >
                      {displayValue === null ? 'NA' : niceR(displayValue)}
                    </text>
                  </g>
                );
              })}
            </g>
          ))}
          <g transform={`translate(${legendX} ${top})`}>
            <text className="chart-axis-label" x="0" y="-14">r</text>
            <rect width="14" height={legendHeight / 3} rx="4" fill="#b4532a" opacity="0.82" />
            <rect y={legendHeight / 3} width="14" height={legendHeight / 3} fill="#f1f5f9" />
            <rect y={(legendHeight / 3) * 2} width="14" height={legendHeight / 3} rx="4" fill="#1d6476" opacity="0.82" />
            <text className="chart-axis-text" x="22" y="5">positive</text>
            <text className="chart-axis-text" x="22" y={legendHeight / 2 + 4}>0</text>
            <text className="chart-axis-text" x="22" y={legendHeight - 2}>negative</text>
            <g transform={`translate(0 ${legendHeight + 38})`}>
              <text className="chart-axis-label" x="0" y="-14">Stage color</text>
              {heatmap.x.map((stage, index) => (
                <g key={`stage-legend-${stage}`} transform={`translate(0 ${index * 22})`}>
                  <rect width="14" height="18" rx="3" fill={stageCategoryColor(stage)} />
                  <text className="chart-axis-text" x="22" y="13">{stage}</text>
                </g>
              ))}
            </g>
          </g>
        </svg>
      </div>
      <span className="plot-caption">
        {niceCount(flat.length)} stage-specific correlations visualized from {niceCount(visibleY.length)} targets
        {omittedRows ? `; ${niceCount(omittedRows)} lower-ranked targets hidden from the heatmap view. ` : '. '}
      </span>
      <InfoNotice label="Stage heatmap scoring">
        The first row uses all {niceCount(heatmap.y.length)} retained heatmap genes to show the mean absolute
        stage-specific correlation (mean |r|, range 0–1). Its fill identifies the stage category and does not encode
        score magnitude; the score is descriptive, not a p-value or pathway-activity score.
      </InfoNotice>
    </Section>
  );
}

function AssociationSubtypeControls({ state, setState, subtypes, loading, runAnalysis }) {
  return (
    <section className="analysis-controls">
      <div className="analysis-controls__header">
        <div>
          <span className="eyebrow">Controls</span>
          <h3 className="context-heading">
            <ContextLabel type="patient">Patient</ContextLabel>
            <span>and</span>
            <ContextLabel type="cell">Cell-line Subtypes</ContextLabel>
          </h3>
        </div>
        <button className="secondary-button" type="button" disabled={loading} onClick={runAnalysis}>
          {loading ? 'Updating...' : 'Update associations'}
        </button>
      </div>
      <div className="analysis-controls__grid">
        <InfoField className="field-group">
          <label htmlFor="association-patient-subtype"><ContextLabel type="patient">Patient subtype</ContextLabel></label>
          <select
            id="association-patient-subtype"
            value={state.subtype}
            onChange={(event) => setState((current) => ({ ...current, subtype: event.target.value }))}
          >
            {subtypes.map((subtype) => (
              <option key={subtype} value={subtype}>{subtype}</option>
            ))}
          </select>
          <InfoNotice label="Search option information">Applied to patient correlation and relationship context.</InfoNotice>
        </InfoField>
        <InfoField className="field-group">
          <label htmlFor="association-ccle-subtype"><ContextLabel type="cell">CCLE subtype</ContextLabel></label>
          <select
            id="association-ccle-subtype"
            value={state.ccleSubtype}
            disabled={state.targetModality === 'protein_expression'}
            onChange={(event) => setState((current) => ({ ...current, ccleSubtype: event.target.value }))}
          >
            {subtypes.map((subtype) => (
              <option key={subtype} value={subtype}>{subtype}</option>
            ))}
          </select>
          <InfoNotice label="Search option information">Applied independently to CCLE expression–AUC and cell-line evidence.</InfoNotice>
        </InfoField>
      </div>
    </section>
  );
}

function CorrelationWorkspace({
  result,
  state,
  setState,
  subtypes,
  loading,
  runAnalysis,
  pathwayScope,
  onPathwayScopeChange,
  correlationEvidence,
  correlationGeneCount,
}) {
  return (
    <WorkspaceBlock id="evidence-correlations" title="Correlation" eyebrow="Patient and cell-line associations" scope={[patientAnalysisScope(result.correlation), cellAnalysisScope(result.correlation)]}>
      {(result.correlation?.warnings || []).length ? (
        <WarningNotice label="Correlation analysis warnings">
          {result.correlation.warnings.map((warning) => <p key={warning}>{warning}</p>)}
        </WarningNotice>
      ) : null}
      <AssociationSubtypeControls
        state={state}
        setState={setState}
        subtypes={subtypes}
        loading={loading}
        runAnalysis={runAnalysis}
      />
      <CorrelationThresholdLists result={result} state={state} />
      <CorrelationHeatmap result={result} />
      {state.evidence.pathways ? (
        <PathwayEvidence
          result={result}
          state={state}
          scope={pathwayScope}
          onScopeChange={onPathwayScopeChange}
          correlationEvidence={correlationEvidence}
          correlationGeneCount={correlationGeneCount}
        />
      ) : null}
    </WorkspaceBlock>
  );
}

function fdrMagnitude(value) {
  const numeric = Number(value);
  if (!Number.isFinite(numeric)) return 0;
  if (numeric <= 0) return 12;
  return Math.min(-Math.log10(Math.max(numeric, 1e-12)), 12);
}

function PathwayEffectChart({ rows }) {
  const chartRows = useMemo(
    () =>
      [...rows]
        .filter((row) => Number.isFinite(Number(row.r)))
        .sort((a, b) => Math.abs(Number(b.r)) - Math.abs(Number(a.r)) || fdrMagnitude(b.fdr) - fdrMagnitude(a.fdr))
        .slice(0, 24)
        .reverse(),
    [rows],
  );
  if (!chartRows.length) return null;
  const maxEffect = Math.max(0.3, ...chartRows.map((row) => Math.abs(Number(row.r))).filter(Number.isFinite));
  const longestLabel = Math.max(...chartRows.map((row) => String(row.name || '').length));
  const left = Math.min(650, Math.max(330, longestLabel * 6.8 + 26));
  const right = 70;
  const top = 26;
  const rowHeight = 30;
  const axisWidth = 560;
  const width = left + axisWidth + right;
  const height = top + chartRows.length * rowHeight + 56;
  const minX = -maxEffect * 1.08;
  const maxX = maxEffect * 1.08;
  const zeroX = effectX(0, minX, maxX, left, axisWidth);
  const ticks = [-maxEffect, 0, maxEffect];
  return (
    <div className="plot-shell plot-shell--scrollable">
      <svg className="chart-svg chart-svg--centered" width={width} height={height} role="img" aria-label="Pathway effect and FDR dot plot">
        <line className="chart-zero-line" x1={zeroX} x2={zeroX} y1={top - 12} y2={height - 40} />
        {ticks.map((tick) => {
          const x = effectX(tick, minX, maxX, left, axisWidth);
          return (
            <g key={tick}>
              <line className="chart-grid-line" x1={x} x2={x} y1={top - 12} y2={height - 40} />
              <text className="chart-axis-text" x={x} y={height - 18} textAnchor="middle">
                {niceR(tick)}
              </text>
            </g>
          );
        })}
        <text className="chart-axis-label" x={left + axisWidth / 2} y={height - 2} textAnchor="middle">
          Target–pathway correlation (r)
        </text>
        <text
          className="chart-axis-label"
          x="18"
          y={(top + height - 40) / 2}
          textAnchor="middle"
          transform={`rotate(-90 18 ${(top + height - 40) / 2})`}
        >
          Pathway
        </text>
        {chartRows.map((row, index) => {
          const effect = Number(row.r);
          const y = top + index * rowHeight;
          const x = effectX(effect, minX, maxX, left, axisWidth);
          const radius = Math.min(16, 5 + fdrMagnitude(row.fdr) * 0.85);
          return (
            <g key={rowKey(row, index)}>
              <text className="chart-axis-text chart-axis-text--row" x={left - 12} y={y + 5} textAnchor="end">
                <title>{row.name}</title>
                {row.name}
              </text>
              <line className="chart-row-line" x1={left} x2={left + axisWidth} y1={y} y2={y} />
              <circle cx={x} cy={y} r={radius} fill={correlationColor(effect)} stroke="#ffffff" strokeWidth="1.5">
                <title>{`${row.name} · r=${niceR(effect)} · FDR=${niceP(row.fdr)} · n=${niceCount(row.n)}`}</title>
              </circle>
            </g>
          );
        })}
      </svg>
    </div>
  );
}

function CorrelationGenePathwayChart({ rows }) {
  const chartRows = useMemo(() => {
    const grouped = new Map();
    rows.forEach((row) => {
      const pathway = row.pathway_name || row.name;
      if (!pathway || !row.source_gene) return;
      const key = `${pathway}|${row.source || 'Unknown'}`;
      const item = grouped.get(key) || {
        pathway,
        source: row.source || 'Unknown',
        genes: new Map(),
      };
      item.genes.set(row.source_gene, Number(row.source_gene_r));
      grouped.set(key, item);
    });
    return [...grouped.values()]
      .map((item) => ({
        ...item,
        geneCount: item.genes.size,
        strongestAbsR: Math.max(0, ...[...item.genes.values()].map((value) => Math.abs(value)).filter(Number.isFinite)),
      }))
      .sort((a, b) => b.geneCount - a.geneCount || b.strongestAbsR - a.strongestAbsR || a.pathway.localeCompare(b.pathway))
      .slice(0, 20)
      .reverse();
  }, [rows]);
  if (!chartRows.length) return null;

  const maxCount = Math.max(1, ...chartRows.map((row) => row.geneCount));
  const longestLabel = Math.max(...chartRows.map((row) => row.pathway.length));
  const left = Math.min(650, Math.max(330, longestLabel * 6.8 + 26));
  const axisWidth = 480;
  const right = 64;
  const top = 28;
  const rowHeight = 30;
  const width = left + axisWidth + right;
  const height = top + chartRows.length * rowHeight + 58;
  const x = (count) => left + (Number(count) / maxCount) * axisWidth;
  const ticks = [...new Set([0, Math.ceil(maxCount / 2), maxCount])];
  return (
    <div className="plot-shell plot-shell--scrollable">
      <svg className="chart-svg chart-svg--centered" width={width} height={height} role="img" aria-label="Pathway membership count across correlation genes">
        {ticks.map((tick) => (
          <g key={tick}>
            <line className="chart-grid-line" x1={x(tick)} x2={x(tick)} y1={top - 12} y2={height - 42} />
            <text className="chart-axis-text" x={x(tick)} y={height - 20} textAnchor="middle">
              {niceCount(tick)}
            </text>
          </g>
        ))}
        <text className="chart-axis-label" x={left + axisWidth / 2} y={height - 2} textAnchor="middle">
          Correlation genes with pathway membership (count)
        </text>
        <text
          className="chart-axis-label"
          x="18"
          y={(top + height - 42) / 2}
          textAnchor="middle"
          transform={`rotate(-90 18 ${(top + height - 42) / 2})`}
        >
          Pathway
        </text>
        {chartRows.map((row, index) => {
          const y = top + index * rowHeight;
          const genes = [...row.genes.keys()].sort();
          return (
            <g key={`${row.pathway}-${row.source}`}>
              <text className="chart-axis-text chart-axis-text--row" x={left - 12} y={y + 5} textAnchor="end">
                <title>{`${row.pathway} (${row.source})`}</title>
                {row.pathway}
              </text>
              <line className="chart-row-line" x1={left} x2={left + axisWidth} y1={y} y2={y} />
              <line x1={left} x2={x(row.geneCount)} y1={y} y2={y} stroke="#78aab5" strokeWidth="5" strokeLinecap="round" />
              <circle cx={x(row.geneCount)} cy={y} r="7" fill="#2b7c8f">
                <title>{`${row.pathway} · ${row.source} · ${niceCount(row.geneCount)} correlation genes: ${genes.join(', ')}`}</title>
              </circle>
              <text className="chart-axis-text" x={x(row.geneCount) + 12} y={y + 4}>
                {niceCount(row.geneCount)}
              </text>
            </g>
          );
        })}
      </svg>
    </div>
  );
}

function PathwayEvidence({
  result,
  state,
  scope,
  onScopeChange,
  correlationEvidence,
  correlationGeneCount,
}) {
  const inputRows = mergeDirections(result?.correlation?.result?.gene_pathway, state.fdrFilter, state.supportFilter);
  const evidenceItems = scopedEvidenceItems(result, correlationEvidence, scope);
  const inputGeneCount = result?.correlation?.request?.target_items?.length
    || scopedEvidenceItems(result, null, 'input').length
    || 1;
  const correlationRows = scopedRelationshipRows(evidenceItems, 'pathway_membership').map((row) => ({
    ...row,
    name: row.pathway_name,
  }));
  const rows = scope === 'correlation' ? correlationRows : inputRows;
  const [pathwaySource, setPathwaySource] = useState('All');
  const [scatterState, setScatterState] = useState({
    row: null,
    payload: null,
    loading: false,
    error: '',
  });
  const sourceCounts = useMemo(() => {
    const counts = new Map();
    rows.forEach((row) => {
      const source = row.source || 'Unknown';
      counts.set(source, (counts.get(source) || 0) + 1);
    });
    return [...counts.entries()].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]));
  }, [rows]);
  const availableSources = sourceCounts.map(([source]) => source);
  const effectiveSource = pathwaySource === 'All' || availableSources.includes(pathwaySource) ? pathwaySource : 'All';
  const visibleRows = effectiveSource === 'All'
    ? rows
    : rows.filter((row) => (row.source || 'Unknown') === effectiveSource);
  const targetLabel = state.targetModality === 'protein_expression' ? 'Patient protein pathway scores' : 'Patient pathway scores';
  const request = result?.correlation?.request || {};

  async function openScatter(row) {
    setScatterState({ row, payload: null, loading: true, error: '' });
    try {
      const payload = await apiPost('/api/v1/analyze/correlation-scatter', {
        datasets: request.datasets || state.datasets,
        subtype: request.subtype || state.subtype,
        mutation_filters: request.mutation_filters || state.mutationFilters || {},
        stage_filters: request.stage_filters || state.stageFilters || {},
        target_type: request.target_type || 'gene',
        target_items: scope === 'correlation'
          ? [row.source_gene].filter(Boolean)
          : request.target_items || [result?.gene].filter(Boolean),
        target_modality: request.target_modality || state.targetModality,
        feature_name: row.name,
        feature_type: 'pathway',
        correlation_method: request.correlation_method || state.method,
        stage_feature: request.stage_feature || state.stageFeature,
      });
      setScatterState({ row, payload, loading: false, error: '' });
    } catch (scatterError) {
      setScatterState({
        row,
        payload: null,
        loading: false,
        error: scatterError.message || 'Pathway scatterplot lookup failed.',
      });
    }
  }

  return (
    <Section
      id="evidence-pathways"
      title="Pathways"
      scope={scope === 'input' ? patientAnalysisScope(result.correlation) : [REFERENCE_SCOPE, `Gene selection: ${patientAnalysisScope(result.correlation)}`]}
      eyebrow={scope === 'correlation' ? 'Relationship DB pathway membership' : targetLabel}
      confidence={scope === 'input' ? result?.correlation?.result?.gene_pathway?.confidence : null}
      action={
        <div className="section-filter">
          <span className="row-count">{niceCount(visibleRows.length)} / {niceCount(rows.length)} rows</span>
          <EvidenceScopeControl
            noun="Pathways"
            value={scope}
            onChange={onScopeChange}
            correlationGeneCount={correlationGeneCount}
            inputGeneCount={inputGeneCount}
          />
          <label>
            <span>Source</span>
            <select value={effectiveSource} onChange={(event) => setPathwaySource(event.target.value)}>
              <option value="All">All sources</option>
              {sourceCounts.map(([source, count]) => (
                <option key={source} value={source}>
                  {source} ({niceCount(count)})
                </option>
              ))}
            </select>
          </label>
        </div>
      }
    >
      {scope === 'correlation' && correlationEvidence?.loading ? (
        <div className="alert">Loading pathway membership for the top correlation genes...</div>
      ) : null}
      {scope === 'correlation' && correlationEvidence?.error ? (
        <WarningNotice>{correlationEvidence.error}</WarningNotice>
      ) : null}
      {scope === 'input' ? <PathwayEffectChart rows={visibleRows} /> : (
        <>
          <CorrelationGenePathwayChart rows={visibleRows} />
          <InfoNotice label="About this analysis">
            Correlation-gene mode lists pathway membership for the top {niceCount(correlationGeneCount)} genes ranked by absolute correlation with the input target score. The chart reports membership coverage, not enrichment significance. Gene r/FDR describe the target-score-to-gene correlation; cohort median is the pathway score summary and is not a recomputed target–pathway correlation. Mutation and stage filters affect correlation-gene selection, while Relationship DB evidence remains dataset/subtype contextual.
          </InfoNotice>
        </>
      )}
      <PaginatedDataTable
        rows={visibleRows}
        columns={scope === 'correlation'
          ? [
              { key: 'source_gene', label: 'Correlation gene' },
              { key: 'source_gene_r', label: 'Gene r', render: (row) => <EffectCell value={row.source_gene_r} /> },
              { key: 'source_gene_fdr', label: 'Gene FDR', render: (row) => niceP(row.source_gene_fdr) },
              {
                key: 'name',
                label: 'Pathway',
                render: (row) => (
                  <button type="button" className="table-link-button" onClick={() => openScatter(row)}>
                    {row.name}
                  </button>
                ),
              },
              { key: 'source', label: 'Source', render: (row) => row.source || 'Unknown' },
              { key: 'member_count', label: 'Members', render: (row) => niceCount(row.member_count) },
              { key: 'median_score', label: 'Cohort median', render: (row) => niceR(row.median_score) },
              { key: 'evidence_source', label: 'Evidence' },
            ]
          : [
              {
                key: 'name',
                label: 'Pathway',
                render: (row) => (
                  <button type="button" className="table-link-button" onClick={() => openScatter(row)}>
                    {row.name}
                  </button>
                ),
              },
              { key: 'source', label: 'Source', render: (row) => row.source || 'Unknown' },
              { key: 'direction', label: 'Direction', render: (row) => <Pill tone={row.r < 0 ? 'teal' : 'orange'}>{row.direction}</Pill> },
              { key: 'r', label: 'Effect', render: (row) => <EffectCell value={row.r} /> },
              { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
              { key: 'n', label: 'n', render: (row) => niceCount(row.n) },
              { key: 'member_count', label: 'Members', render: (row) => niceCount(row.member_count) },
              { key: 'support', label: 'Support', render: (row) => <SupportCell row={row} /> },
            ]}
        empty={scope === 'correlation'
          ? 'No pathway membership evidence is available for the selected correlation genes.'
          : 'No pathway correlations match the current filters.'}
      />
      <CorrelationScatterModal
        scatterState={scatterState}
        onClose={() => setScatterState({ row: null, payload: null, loading: false, error: '' })}
      />
    </Section>
  );
}

function InteractionEvidence({
  result,
  state,
  scope,
  correlationEvidence,
}) {
  const inputEvidenceItems = scopedEvidenceItems(result, null, 'input');
  if (scope === 'correlation') {
    return (
      <CorrelationInteractionEvidence
        evidenceItems={scopedEvidenceItems(result, correlationEvidence, scope)}
        targetModality={state.targetModality}
        sourceMode="correlation"
      />
    );
  }
  if (result?.correlation?.request?.target_type === 'signature') {
    return (
      <CorrelationInteractionEvidence
        evidenceItems={inputEvidenceItems}
        targetModality={state.targetModality}
        sourceMode="input"
      />
    );
  }
  if (state.targetModality === 'protein_expression') {
    return (
      <>
        <ProteinProductEvidence result={result} />
        <ProteinPpiEvidence result={result} />
        <ProteinRnaEvidence result={result} />
      </>
    );
  }
  return (
    <>
      <RnaRnaEvidence result={result} />
      <RnaProteinEvidence result={result} />
    </>
  );
}

function CorrelationInteractionEvidence({ evidenceItems, targetModality, sourceMode = 'correlation' }) {
  const isInput = sourceMode === 'input';
  const sourceName = isInput ? 'Input Gene' : 'Correlation Gene';
  const sourceNamePlural = isInput ? 'Input Genes' : 'Correlation Genes';
  const sourceColumns = [
    { key: 'source_gene', label: isInput ? 'Input gene' : 'Correlation gene' },
    ...(isInput
      ? []
      : [
          { key: 'source_gene_r', label: 'Gene r', render: (row) => <EffectCell value={row.source_gene_r} /> },
          { key: 'source_gene_fdr', label: 'Gene FDR', render: (row) => niceP(row.source_gene_fdr) },
        ]),
  ];
  if (targetModality === 'protein_expression') {
    const products = scopedRelationshipRows(evidenceItems, 'protein_products');
    const ppi = scopedRelationshipRows(evidenceItems, 'protein_protein_interactions');
    const proteinRna = scopedRelationshipRows(evidenceItems, 'protein_rna_interactions');
    return (
      <>
        <Section title={`Protein Products by ${sourceNamePlural}`} eyebrow="TCGA protein matrix" action={<span className="row-count">{products.length} rows</span>}>
          <PaginatedDataTable
            rows={products}
            columns={[
              ...sourceColumns,
              { key: 'protein_name', label: 'Protein product' },
              { key: 'source', label: 'Source' },
            ]}
            empty={`No TCGA protein products are mapped to the selected ${sourceName.toLowerCase()}s.`}
          />
        </Section>
        <Section title={`Protein-Protein Interactions by ${sourceNamePlural}`} eyebrow="STRING / IntAct" action={<span className="row-count">{ppi.length} rows</span>}>
          <PaginatedDataTable
            rows={ppi}
            columns={[
              ...sourceColumns,
              { key: 'related_gene', label: 'Related gene' },
              { key: 'evidence_source', label: 'Source' },
              { key: 'support_type', label: 'Support' },
              { key: 'interaction_score', label: 'Score', render: (row) => niceR(row.interaction_score) },
              { key: 'evidence_count', label: 'Evidence', render: (row) => niceCount(row.evidence_count) },
            ]}
            empty={`No protein-protein interactions are available for the selected ${sourceName.toLowerCase()}s.`}
          />
        </Section>
        <Section title={`Protein-RNA Interactions by ${sourceNamePlural}`} eyebrow="RNAInter / ENCORI / NPInter" action={<span className="row-count">{proteinRna.length} rows</span>}>
          <PaginatedDataTable
            rows={proteinRna}
            columns={[
              ...sourceColumns,
              { key: 'rna_symbol', label: 'RNA / gene' },
              { key: 'protein_category', label: 'Protein category' },
              { key: 'evidence_class', label: 'Evidence class', render: (row) => rnaProteinEdgeClass(row) },
              { key: 'rna_category', label: 'RNA type' },
              { key: 'evidence_sources', label: 'Sources' },
              { key: 'evidence_summary', label: 'Evidence detail' },
              { key: 'evidence_count', label: 'Evidence', render: (row) => niceCount(row.evidence_count) },
              { key: 'max_score', label: 'Score', render: (row) => niceR(row.max_score) },
            ]}
            empty={`No protein-RNA interactions are available for the selected ${sourceName.toLowerCase()}s.`}
          />
        </Section>
      </>
    );
  }

  const rnaRna = scopedRelationshipRows(evidenceItems, 'rna_rna_interactions');
  const rnaProtein = scopedRelationshipRows(evidenceItems, 'rna_protein_interactions');
  return (
    <>
      <Section title={`RNA-RNA Interactions by ${sourceNamePlural}`} eyebrow="RNAInter / ENCORI / NPInter" action={<span className="row-count">{rnaRna.length} rows</span>}>
        <PaginatedDataTable
          rows={rnaRna}
          columns={[
            ...sourceColumns,
            { key: 'related_gene', label: 'RNA / gene' },
            { key: 'related_category', label: 'Type' },
            { key: 'evidence_sources', label: 'Sources' },
            {
              key: 'source_count',
              label: 'Evidence',
              render: (row) => `${niceCount(row.source_count)}${row.evidence_sources ? ` (${row.evidence_sources})` : ''}`,
            },
            { key: 'max_score', label: 'Score', render: (row) => niceR(row.max_score) },
          ]}
          empty={`No RNA-RNA interactions are available for the selected ${sourceName.toLowerCase()}s.`}
        />
      </Section>
      <Section title={`RNA-Protein Interactions by ${sourceNamePlural}`} eyebrow="RNAInter / ENCORI / NPInter" action={<span className="row-count">{rnaProtein.length} rows</span>}>
        <PaginatedDataTable
          rows={rnaProtein}
          columns={[
            ...sourceColumns,
            { key: 'protein_gene', label: 'Protein gene' },
            { key: 'protein_category', label: 'Protein category' },
            { key: 'evidence_class', label: 'Evidence class', render: (row) => rnaProteinEdgeClass(row) },
            { key: 'evidence_sources', label: 'Sources' },
            { key: 'evidence_summary', label: 'Evidence detail' },
            { key: 'evidence_count', label: 'Evidence', render: (row) => niceCount(row.evidence_count) },
            { key: 'max_score', label: 'Score', render: (row) => niceR(row.max_score) },
          ]}
          empty={`No RNA-protein interactions are available for the selected ${sourceName.toLowerCase()}s.`}
        />
      </Section>
    </>
  );
}

const EDGE_STYLE = {
  'RNA-RNA': '#2b7c8f',
  'RNA-Protein': '#7c5a9b',
  PPI: '#c86b38',
  'Protein-RNA': '#2c9b78',
};

const RNA_PROTEIN_EDGE_STYLE = {
  'RBP-RNA binding': {
    color: '#2563a9',
    dash: '',
    description: 'The source explicitly categorizes the protein as an RNA-binding protein.',
  },
  'CLIP/RIP-supported binding': {
    color: '#0f766e',
    dash: '',
    description: 'The reported assay supports protein-RNA binding, without reclassifying the protein itself as an RBP.',
  },
  'Other protein-RNA evidence': {
    color: '#7c5a9b',
    dash: '2 5',
    description: 'The source reports a protein-RNA relationship, but the available annotation does not justify a direct-binding or TF-DNA mechanism label.',
  },
};

const TF_REGULATORY_EDGE_STYLE = {
  'ChIP-Atlas near-TSS binding': {
    color: '#c24135',
    dash: '7 5',
    description: 'ChIP-Atlas reports TF binding near the target-gene TSS; this is TF-DNA binding evidence, not regulatory direction.',
  },
  'KnockTF perturbation response': {
    color: '#a21caf',
    dash: '',
    description: 'KnockTF reports target-expression response after TF perturbation; it is functional perturbation evidence, not direct RNA binding.',
  },
  'ChIP-Atlas + KnockTF': {
    color: '#9f1239',
    dash: '',
    description: 'The TF-target pair has both near-TSS ChIP binding and KnockTF perturbation support.',
  },
};

function rnaProteinEdgeClass(row) {
  const proteinCategory = String(row?.protein_category || '').toUpperCase();
  const evidenceText = `${row?.evidence_summary || ''} ${row?.evidence_sources || ''}`.toUpperCase();
  const hasRnaBindingAssay = /(^|[^A-Z])(PAR-?CLIP|HITS-?CLIP|ICLIP|ECLIP|CLIP(?:-SEQ)?|RIP(?:-SEQ|-CHIP)?|RNA PULL-?DOWN|EMSA|CLASH)([^A-Z]|$)/.test(evidenceText);
  if (proteinCategory.includes('RBP') || proteinCategory.includes('RNA-BINDING')) return 'RBP-RNA binding';
  if (hasRnaBindingAssay) return 'CLIP/RIP-supported binding';
  return 'Other protein-RNA evidence';
}

function interactionEdgeStyle(edge, group) {
  const classified = RNA_PROTEIN_EDGE_STYLE[edge.edgeClass]
    || TF_REGULATORY_EDGE_STYLE[edge.edgeClass];
  if (classified) return classified;
  return {
    color: EDGE_STYLE[edge.type] || group.color || '#64748b',
    dash: '',
    description: edge.type,
  };
}

const NETWORK_NODE_TYPES = [
  { key: 'mrna', label: 'mRNA' },
  { key: 'mirna', label: 'miRNA' },
  { key: 'lncrna', label: 'lncRNA' },
  { key: 'other-rna', label: 'Other RNA' },
  { key: 'protein', label: 'Protein / TF / RBP' },
];

function classifyRnaNetworkNode(gene, category) {
  const normalizedCategory = String(category || '').trim().toUpperCase();
  const normalizedGene = String(gene || '').trim().toUpperCase();
  if (
    normalizedCategory.includes('MIRNA')
    || /(^|[-_])MIR(?:NA)?[-_0-9]/.test(normalizedGene)
    || normalizedGene.includes('LET-7')
  ) return 'mirna';
  if (normalizedCategory.includes('LNCRNA') || normalizedCategory.includes('LONG NON')) return 'lncrna';
  if (normalizedCategory === 'MRNA' || normalizedCategory.includes('MESSENGER')) return 'mrna';
  return 'other-rna';
}

function dominantNetworkNodeType(candidates, fallback) {
  const counts = candidates.reduce((result, candidate) => {
    if (candidate) result.set(candidate, (result.get(candidate) || 0) + 1);
    return result;
  }, new Map());
  return [...counts.entries()]
    .sort((a, b) => b[1] - a[1] || NETWORK_NODE_TYPES.findIndex((item) => item.key === a[0]) - NETWORK_NODE_TYPES.findIndex((item) => item.key === b[0]))
    .map(([nodeType]) => nodeType)[0] || fallback;
}

function polygonPoints(cx, cy, radius, sides, rotation = -Math.PI / 2) {
  return Array.from({ length: sides }, (_, index) => {
    const angle = rotation + (index / sides) * Math.PI * 2;
    return `${cx + Math.cos(angle) * radius},${cy + Math.sin(angle) * radius}`;
  }).join(' ');
}

function NetworkNodeShape({ nodeType, x, y, size, className }) {
  if (nodeType === 'protein') {
    return (
      <rect
        x={x - size * 1.05}
        y={y - size * 0.86}
        width={size * 2.1}
        height={size * 1.72}
        rx={size * 0.34}
        className={className}
        data-node-type={nodeType}
      />
    );
  }
  if (nodeType === 'mirna') {
    return <polygon points={polygonPoints(x, y, size * 1.12, 4, Math.PI / 4)} className={className} data-node-type={nodeType} />;
  }
  if (nodeType === 'lncrna') {
    return <polygon points={polygonPoints(x, y, size * 1.08, 6, 0)} className={className} data-node-type={nodeType} />;
  }
  if (nodeType === 'other-rna') {
    return <polygon points={polygonPoints(x, y, size * 1.08, 3)} className={className} data-node-type={nodeType} />;
  }
  return <circle cx={x} cy={y} r={size} className={className} data-node-type="mrna" />;
}

const INTERACTION_NETWORK_SPECS = [
  {
    key: 'rna_rna_interactions',
    type: 'RNA-RNA',
    title: 'RNA-RNA',
    eyebrow: 'RNAInter / ENCORI / NPInter',
    relatedLabel: 'RNA / gene',
    getRelated: (row) => row.related_gene,
    getSource: (row) => row.evidence_sources,
    getScore: (row) => row.max_score,
    getTargetNodeType: (row, gene) => classifyRnaNetworkNode(gene, row.query_category),
    getRelatedNodeType: (row, gene) => classifyRnaNetworkNode(gene, row.related_category),
    empty: 'No RNA-RNA interaction rows are available.',
  },
  {
    key: 'rna_protein_interactions',
    type: 'RNA-Protein',
    title: 'RNA-Protein',
    eyebrow: 'RNAInter / ENCORI / NPInter',
    relatedLabel: 'Protein gene',
    getRelated: (row) => row.protein_gene,
    getSource: (row) => row.evidence_sources,
    getScore: (row) => row.max_score,
    getEdgeClass: rnaProteinEdgeClass,
    getTargetNodeType: (row, gene) => classifyRnaNetworkNode(gene, row.rna_category),
    getRelatedNodeType: () => 'protein',
    empty: 'No RNA-Protein interaction rows are available.',
  },
  {
    key: 'protein_rna_interactions',
    type: 'Protein-RNA',
    title: 'Protein-RNA',
    eyebrow: 'RNAInter / ENCORI / NPInter',
    relatedLabel: 'RNA / gene',
    getRelated: (row) => row.rna_symbol,
    getSource: (row) => row.evidence_sources,
    getScore: (row) => row.max_score,
    getEdgeClass: rnaProteinEdgeClass,
    getTargetNodeType: () => 'protein',
    getRelatedNodeType: (row, gene) => classifyRnaNetworkNode(gene, row.rna_category),
    empty: 'No Protein-RNA interaction rows are available.',
  },
  {
    key: 'protein_protein_interactions',
    type: 'PPI',
    title: 'PPI',
    eyebrow: 'STRING',
    relatedLabel: 'Protein gene',
    getRelated: (row) => row.related_gene,
    getSource: (row) => row.evidence_source,
    getScore: (row) => row.interaction_score,
    getTargetNodeType: () => 'protein',
    getRelatedNodeType: () => 'protein',
    empty: 'No protein-protein interaction rows are available.',
  },
];

function formatNetworkScore(value) {
  if (!hasFiniteMetric(value)) return 'NA';
  const numeric = Number(value);
  return Math.abs(numeric) >= 10 ? niceCount(Math.round(numeric)) : niceR(numeric);
}

function networkEdgeWeight(value) {
  if (!hasFiniteMetric(value)) return 0.36;
  const numeric = Math.abs(Number(value));
  return Math.min(numeric > 1 ? numeric / 1000 : numeric, 1);
}

function compactNodeLabel(value) {
  const text = String(value || '');
  return text.length > 13 ? `${text.slice(0, 11)}...` : text;
}

function interactionNetworkGroups(result, evidenceItems) {
  const items = evidenceItems?.length
    ? evidenceItems
    : scopedEvidenceItems(result, null, 'input');
  const multiTarget = items.length > 1;
  return INTERACTION_NETWORK_SPECS.map((spec) => {
    const candidateEdges = items.flatMap((item) =>
      (item.relationships?.result?.[spec.key] || [])
        .map((row) => ({
          target: item.gene,
          related: spec.getRelated(row),
          type: spec.type,
          source: spec.getSource(row),
          score: spec.getScore(row),
          edgeClass: spec.getEdgeClass ? spec.getEdgeClass(row) : spec.type,
          evidenceDetail: row.evidence_summary,
          targetNodeType: spec.getTargetNodeType ? spec.getTargetNodeType(row, item.gene) : 'mrna',
          relatedNodeType: spec.getRelatedNodeType ? spec.getRelatedNodeType(row, spec.getRelated(row)) : 'mrna',
          targetCorrelation: item.correlation?.r,
        }))
        .filter((edge) => edge.target && edge.related && edge.target !== edge.related)
        .sort((a, b) => networkEdgeWeight(b.score) - networkEdgeWeight(a.score))
        .slice(0, multiTarget ? 2 : 18),
    );
    const seen = new Set();
    const edges = candidateEdges
      .filter((edge) => edge.target && edge.related)
      .filter((edge) => {
        const key = `${edge.target}|${edge.related}|${edge.edgeClass}`;
        if (seen.has(key)) return false;
        seen.add(key);
        return true;
      })
      .slice(0, multiTarget ? 24 : 18);
    const legend = [...new Set(edges.map((edge) => edge.edgeClass || edge.type))]
      .map((label) => ({
        label,
        color: RNA_PROTEIN_EDGE_STYLE[label]?.color || EDGE_STYLE[label] || EDGE_STYLE[spec.type],
        dash: RNA_PROTEIN_EDGE_STYLE[label]?.dash || '',
        description: RNA_PROTEIN_EDGE_STYLE[label]?.description || label,
      }));
    return {
      ...spec,
      color: EDGE_STYLE[spec.type],
      edges,
      legend,
      multiTarget,
    };
  });
}

function tfRegulatoryEvidenceEdge({
  target,
  related,
  targetNodeType,
  relatedNodeType,
  evidenceClass,
  source,
  score,
  weight,
  evidenceDetail,
  targetCorrelation,
}) {
  return {
    target,
    related,
    targetNodeType,
    relatedNodeType,
    type: 'TF-DNA regulatory',
    edgeClass: evidenceClass,
    source,
    score,
    weight,
    evidenceDetail,
    targetCorrelation,
  };
}

function mergeTfRegulatoryEdges(edges) {
  const merged = new Map();
  edges.forEach((edge) => {
    const key = `${edge.target}|${edge.related}`;
    const current = merged.get(key);
    if (!current) {
      merged.set(key, {
        ...edge,
        evidenceClasses: new Set([edge.edgeClass]),
        sources: new Set([edge.source]),
        evidenceDetails: new Set([edge.evidenceDetail].filter(Boolean)),
      });
      return;
    }
    current.evidenceClasses.add(edge.edgeClass);
    current.sources.add(edge.source);
    if (edge.evidenceDetail) current.evidenceDetails.add(edge.evidenceDetail);
    current.weight = Math.max(current.weight || 0, edge.weight || 0);
    current.score = Math.max(Number(current.score) || 0, Number(edge.score) || 0);
  });
  return [...merged.values()].map((edge) => {
    const combined = edge.evidenceClasses.size > 1;
    return {
      ...edge,
      edgeClass: combined ? 'ChIP-Atlas + KnockTF' : [...edge.evidenceClasses][0],
      source: [...edge.sources].join('; '),
      evidenceDetail: [...edge.evidenceDetails].join(' · '),
      sourceCount: edge.sources.size,
    };
  });
}

function tfRegulatoryNetworkGroups(result, evidenceItems) {
  const items = evidenceItems?.length
    ? evidenceItems
    : scopedEvidenceItems(result, null, 'input');
  const multiTarget = items.length > 1;

  const groups = [
    {
      key: 'tf_regulators_of_query',
      title: 'TF proteins → query mRNA',
      direction: 'related-to-target',
      empty: 'No KnockTF or ChIP-Atlas regulator evidence is available for the query gene.',
      edgesForItem: (item) => {
        const relationships = item.relationships?.result || {};
        const knocktf = (relationships.knocktf_regulators || []).map((row) => tfRegulatoryEvidenceEdge({
          target: item.gene,
          related: row.regulator_tf,
          targetNodeType: 'mrna',
          relatedNodeType: 'protein',
          evidenceClass: 'KnockTF perturbation response',
          source: 'KnockTF',
          score: row.evidence_count,
          weight: Math.min(Math.log2(1 + Number(row.evidence_count || 0)) / 4, 1),
          evidenceDetail: `evidence=${niceCount(row.evidence_count)}; best FDR=${niceP(row.best_corrected_p)}`,
          targetCorrelation: item.correlation?.r,
        }));
        const chipAtlas = (relationships.chip_atlas_regulators || []).map((row) => tfRegulatoryEvidenceEdge({
          target: item.gene,
          related: row.regulator_tf,
          targetNodeType: 'mrna',
          relatedNodeType: 'protein',
          evidenceClass: 'ChIP-Atlas near-TSS binding',
          source: 'ChIP-Atlas',
          score: row.supporting_experiment_count,
          weight: Math.min(Number(row.supporting_experiment_count || 0) / Math.max(Number(row.total_experiment_count || 1), 1), 1),
          evidenceDetail: `experiments=${niceCount(row.supporting_experiment_count)}; max score=${niceR(row.max_binding_score)}`,
          targetCorrelation: item.correlation?.r,
        }));
        return mergeTfRegulatoryEdges([...knocktf, ...chipAtlas]);
      },
    },
    {
      key: 'tf_targets_of_query',
      title: 'Query TF protein → target mRNAs',
      direction: 'target-to-related',
      empty: 'The query gene has no retained KnockTF or ChIP-Atlas target evidence.',
      edgesForItem: (item) => {
        const relationships = item.relationships?.result || {};
        const knocktf = (relationships.knocktf_targets || []).map((row) => tfRegulatoryEvidenceEdge({
          target: item.gene,
          related: row.regulated_gene,
          targetNodeType: 'protein',
          relatedNodeType: 'mrna',
          evidenceClass: 'KnockTF perturbation response',
          source: 'KnockTF',
          score: row.evidence_count,
          weight: Math.min(Math.log2(1 + Number(row.evidence_count || 0)) / 4, 1),
          evidenceDetail: `evidence=${niceCount(row.evidence_count)}; best FDR=${niceP(row.best_corrected_p)}`,
          targetCorrelation: item.correlation?.r,
        }));
        const chipAtlas = (relationships.chip_atlas_targets || []).map((row) => tfRegulatoryEvidenceEdge({
          target: item.gene,
          related: row.regulated_gene,
          targetNodeType: 'protein',
          relatedNodeType: 'mrna',
          evidenceClass: 'ChIP-Atlas near-TSS binding',
          source: 'ChIP-Atlas',
          score: row.supporting_experiment_count,
          weight: Math.min(Number(row.supporting_experiment_count || 0) / Math.max(Number(row.total_experiment_count || 1), 1), 1),
          evidenceDetail: `experiments=${niceCount(row.supporting_experiment_count)}; max score=${niceR(row.max_binding_score)}`,
          targetCorrelation: item.correlation?.r,
        }));
        return mergeTfRegulatoryEdges([...knocktf, ...chipAtlas]);
      },
    },
  ];

  return groups.map((group) => {
    const edges = items.flatMap((item) => group.edgesForItem(item)
      .sort((a, b) => b.sourceCount - a.sourceCount || (b.weight || 0) - (a.weight || 0))
      .slice(0, multiTarget ? 4 : 18))
      .slice(0, multiTarget ? 24 : 18);
    const legend = [...new Set(edges.map((edge) => edge.edgeClass))].map((label) => ({
      label,
      color: TF_REGULATORY_EDGE_STYLE[label].color,
      dash: TF_REGULATORY_EDGE_STYLE[label].dash,
      description: TF_REGULATORY_EDGE_STYLE[label].description,
    }));
    return {
      ...group,
      type: 'TF-DNA regulatory',
      eyebrow: 'KnockTF / ChIP-Atlas',
      color: '#9f1239',
      edges,
      legend,
      multiTarget,
      showEdgeLabels: false,
    };
  });
}

function InteractionNetworkPlot({ group }) {
  const { edges, empty, title, multiTarget } = group;
  const width = multiTarget ? 560 : 420;
  const height = multiTarget ? 420 : 300;
  const cx = width / 2;
  const cy = height / 2;
  const targetIds = [...new Set(edges.map((edge) => edge.target))];
  const targetSet = new Set(targetIds);
  const relatedIds = [...new Set(edges.map((edge) => edge.related))].filter((gene) => !targetSet.has(gene));
  const targetRadius = multiTarget ? Math.min(86, 42 + targetIds.length * 4) : 0;
  const relatedRadius = multiTarget ? 168 : edges.length <= 6 ? 92 : 110;
  const targetNodes = targetIds.map((id, index) => {
    const angle = (index / Math.max(targetIds.length, 1)) * Math.PI * 2 - Math.PI / 2;
    return {
      id,
      x: multiTarget ? cx + Math.cos(angle) * targetRadius : cx,
      y: multiTarget ? cy + Math.sin(angle) * targetRadius : cy,
      primary: true,
      size: multiTarget ? 19 : 24,
      nodeType: dominantNetworkNodeType(
        edges.filter((edge) => edge.target === id).map((edge) => edge.targetNodeType),
        'mrna',
      ),
    };
  });
  const relatedNodes = relatedIds.map((id, index) => {
      const angle = (index / Math.max(relatedIds.length, 1)) * Math.PI * 2 - Math.PI / 2;
      const ringOffset = multiTarget ? (index % 2 ? 10 : -6) : index % 2 ? 12 : -6;
      return {
        id,
        x: cx + Math.cos(angle) * (relatedRadius + ringOffset),
        y: cy + Math.sin(angle) * (relatedRadius + ringOffset),
        size: multiTarget ? 13 : 17,
        nodeType: dominantNetworkNodeType(
          edges.filter((edge) => edge.related === id).map((edge) => edge.relatedNodeType),
          'mrna',
        ),
      };
    });
  const nodes = [...targetNodes, ...relatedNodes];
  const nodeLookup = new Map(nodes.map((node) => [node.id, node]));
  if (!edges.length) return <div className="empty-visual interaction-network-empty">{empty}</div>;
  return (
    <div className="network-shell network-shell--compact">
      <svg viewBox={`0 0 ${width} ${height}`} className="network-svg network-svg--compact" role="img" aria-label={`${title} interaction network`}>
        {group.direction ? (
          <defs>
            {edges.map((edge, index) => {
              const edgeStyle = interactionEdgeStyle(edge, group);
              return (
                <marker
                  id={`network-arrow-${group.key}-${index}`}
                  key={`network-arrow-${group.key}-${index}`}
                  viewBox="0 0 10 10"
                  refX="9"
                  refY="5"
                  markerWidth="8"
                  markerHeight="8"
                  markerUnits="userSpaceOnUse"
                  orient="auto"
                >
                  <path d="M 0 0 L 10 5 L 0 10 z" fill={edgeStyle.color} />
                </marker>
              );
            })}
          </defs>
        ) : null}
        {edges.map((edge, index) => {
          const targetNode = nodeLookup.get(edge.target);
          const relatedNode = nodeLookup.get(edge.related);
          if (!targetNode || !relatedNode) return null;
          const edgeWeight = hasFiniteMetric(edge.weight)
            ? Math.max(0, Math.min(Number(edge.weight), 1))
            : networkEdgeWeight(edge.score);
          const widthScale = 1.25 + edgeWeight * 4;
          const edgeStyle = interactionEdgeStyle(edge, group);
          const sourceNode = group.direction === 'related-to-target' ? relatedNode : targetNode;
          const destinationNode = group.direction === 'related-to-target' ? targetNode : relatedNode;
          const deltaX = destinationNode.x - sourceNode.x;
          const deltaY = destinationNode.y - sourceNode.y;
          const distance = Math.hypot(deltaX, deltaY) || 1;
          const unitX = deltaX / distance;
          const unitY = deltaY / distance;
          const sourcePadding = group.direction ? sourceNode.size * 0.9 : 0;
          const destinationPadding = group.direction ? destinationNode.size * 1.05 + 4 : 0;
          const x1 = sourceNode.x + unitX * sourcePadding;
          const y1 = sourceNode.y + unitY * sourcePadding;
          const x2 = destinationNode.x - unitX * destinationPadding;
          const y2 = destinationNode.y - unitY * destinationPadding;
          const directionLabel = group.direction === 'related-to-target'
            ? `${edge.related} → ${edge.target}`
            : `${edge.target} → ${edge.related}`;
          return (
            <g key={`${edge.type}-${edge.related}-${index}`}>
              <line
                x1={x1}
                y1={y1}
                x2={x2}
                y2={y2}
                stroke={edgeStyle.color}
                strokeWidth={widthScale}
                strokeOpacity="0.78"
                strokeDasharray={edgeStyle.dash || undefined}
                markerEnd={group.direction ? `url(#network-arrow-${group.key}-${index})` : undefined}
              />
              {!multiTarget && group.showEdgeLabels !== false ? (
                <text x={(x1 + x2) / 2} y={(y1 + y2) / 2 - 4} className="network-edge-label">
                  {formatNetworkScore(edge.score)}
                </text>
              ) : null}
              <title>{`${group.direction ? directionLabel : `${edge.target} to ${edge.related}`} · ${edge.edgeClass || edge.type} · ${edgeStyle.description}${group.direction ? '' : ` · score=${formatNetworkScore(edge.score)}`}${hasFiniteMetric(edge.targetCorrelation) ? ` · target-score correlation r=${niceR(edge.targetCorrelation)}` : ''}${edge.source ? ` · ${edge.source}` : ''}${edge.evidenceDetail ? ` · evidence=${edge.evidenceDetail}` : ''}`}</title>
            </g>
          );
        })}
        {nodes.map((node) => (
          <g key={node.id}>
            <NetworkNodeShape
              nodeType={node.nodeType}
              x={node.x}
              y={node.y}
              size={node.size}
              className={node.primary ? 'network-node network-node--primary' : 'network-node'}
            />
            <text x={node.x} y={node.y + 4} className={node.primary ? 'network-label network-label--primary' : 'network-label'} textAnchor="middle">
              {compactNodeLabel(node.id)}
            </text>
            <title>{node.id}</title>
          </g>
        ))}
      </svg>
    </div>
  );
}

function InteractionNetwork({
  result,
  scope,
  onScopeChange,
  correlationEvidence,
  correlationGeneCount,
}) {
  const evidenceItems = scopedEvidenceItems(result, correlationEvidence, scope);
  const inputGeneCount = result?.correlation?.request?.target_items?.length
    || scopedEvidenceItems(result, null, 'input').length
    || 1;
  const groups = interactionNetworkGroups(result, evidenceItems);
  const totalEdges = groups.reduce((sum, group) => sum + group.edges.length, 0);
  return (
    <Section
      title="Interaction Network"
      eyebrow={scope === 'correlation' ? 'Interactome for top correlation genes' : 'Relationship evidence by interaction type'}
      action={
        <div className="section-filter">
          <span className="row-count">{totalEdges} edges</span>
          <EvidenceScopeControl
            noun="Interactome"
            value={scope}
            onChange={onScopeChange}
            correlationGeneCount={correlationGeneCount}
            inputGeneCount={inputGeneCount}
          />
        </div>
      }
    >
      {scope === 'correlation' && correlationEvidence?.loading ? (
        <div className="alert">Loading interactome evidence for the top correlation genes...</div>
      ) : null}
      {scope === 'correlation' && correlationEvidence?.error ? (
        <WarningNotice>{correlationEvidence.error}</WarningNotice>
      ) : null}
      {scope === 'correlation' ? (
        <InfoNotice label="About this analysis">
          Primary nodes are the top {niceCount(correlationGeneCount)} genes ranked by absolute correlation with the input target score. To keep the network readable, each primary gene contributes up to two strongest edges per interaction type; retained lookup rows remain available in the tables below. Mutation and stage filters affect correlation-gene selection, while Relationship DB evidence remains dataset/subtype contextual.
        </InfoNotice>
      ) : null}
      <div className="interaction-network-node-legend" aria-label="Molecule node shapes">
        <span className="interaction-network-node-legend__title">Node shape</span>
        {NETWORK_NODE_TYPES.map((item) => (
          <span key={item.key}>
            <svg viewBox="0 0 24 24" aria-hidden="true">
              <NetworkNodeShape nodeType={item.key} x={12} y={12} size={7} className="network-node" />
            </svg>
            {item.label}
          </span>
        ))}
      </div>
      <InfoNotice label="About this analysis">
        Protein–RNA and RNA–Protein edge classes describe the reported interaction evidence, not the protein's annotation alone. A source protein category of TF is not treated as TF–DNA regulation here. RNA nodes without patient-expression coverage remain source-level evidence and are not subtype-specific measurements.
      </InfoNotice>
      <div className="interaction-network-grid">
        {groups.map((group) => (
          <article className="interaction-network-card" key={group.key}>
            <div className="interaction-network-card__header">
              <div>
                <span className="eyebrow">{group.eyebrow}</span>
                <h3>
                  <i style={{ background: group.color }} />
                  {group.title}
                </h3>
              </div>
              <span className="row-count">{group.edges.length} edges</span>
            </div>
            <InteractionNetworkPlot group={group} />
            {group.legend?.length ? (
              <div className="interaction-network-legend">
                {group.legend.map((item) => (
                  <span key={item.label} title={item.description}>
                    <i
                      style={{
                        borderTop: `${item.dash ? '4px dashed' : '4px solid'} ${item.color}`,
                      }}
                    />
                    {item.label}
                  </span>
                ))}
              </div>
            ) : null}
          </article>
        ))}
        </div>
      </Section>
  );
}

function TfRegulatoryNetwork({
  result,
  scope,
  onScopeChange,
  correlationEvidence,
  correlationGeneCount,
}) {
  const evidenceItems = scopedEvidenceItems(result, correlationEvidence, scope);
  const inputGeneCount = result?.correlation?.request?.target_items?.length
    || scopedEvidenceItems(result, null, 'input').length
    || 1;
  const groups = tfRegulatoryNetworkGroups(result, evidenceItems);
  const totalEdges = groups.reduce((sum, group) => sum + group.edges.length, 0);
  return (
    <Section
      title="TF–DNA / TF–mRNA Regulatory Network"
      eyebrow={scope === 'correlation' ? 'Regulatory evidence for top correlation genes' : 'Separate from protein–RNA binding'}
      action={
        <div className="section-filter">
          <span className="row-count">{niceCount(totalEdges)} edges</span>
          <EvidenceScopeControl
            noun="TF regulatory network"
            value={scope}
            onChange={onScopeChange}
            correlationGeneCount={correlationGeneCount}
            inputGeneCount={inputGeneCount}
          />
        </div>
      }
    >
      <InfoNotice label="About this analysis">
        This block is intentionally separate from Protein–RNA binding. ChIP-Atlas lines indicate TF binding near target DNA/TSS; KnockTF lines indicate target-expression response after TF perturbation. Neither source alone establishes a breast-cancer-subtype-specific regulatory mechanism.
      </InfoNotice>
      <div className="interaction-network-node-legend" aria-label="TF regulatory node shapes">
        <span className="interaction-network-node-legend__title">Node shape</span>
        {NETWORK_NODE_TYPES.filter((item) => ['protein', 'mrna'].includes(item.key)).map((item) => (
          <span key={item.key}>
            <svg viewBox="0 0 24 24" aria-hidden="true">
              <NetworkNodeShape nodeType={item.key} x={12} y={12} size={7} className="network-node" />
            </svg>
            {item.key === 'protein' ? 'TF protein' : 'Target mRNA'}
          </span>
        ))}
      </div>
      <div className="interaction-network-grid">
        {groups.map((group) => (
          <article className="interaction-network-card" key={group.key}>
            <div className="interaction-network-card__header">
              <div>
                <span className="eyebrow">{group.eyebrow}</span>
                <h3><i style={{ background: group.color }} />{group.title}</h3>
              </div>
              <span className="row-count">{niceCount(group.edges.length)} edges</span>
            </div>
            <InteractionNetworkPlot group={group} />
            {group.legend.length ? (
              <div className="interaction-network-legend">
                {group.legend.map((item) => (
                  <span key={item.label} title={item.description}>
                    <i style={{ borderTop: `${item.dash ? '4px dashed' : '4px solid'} ${item.color}` }} />
                    {item.label}
                  </span>
                ))}
              </div>
            ) : null}
          </article>
        ))}
      </div>
    </Section>
  );
}

function InteractionWorkspace({
  result,
  state,
  interactomeScope,
  onInteractomeScopeChange,
  tfScope,
  onTfScopeChange,
  correlationEvidence,
  correlationGeneCount,
}) {
  return (
    <WorkspaceBlock title="Interaction" eyebrow="RNA, protein, PPI, and regulatory evidence" scope={[REFERENCE_SCOPE, `Context annotations · ${result.relationships?.dataset || result.correlation?.request?.datasets?.join(' + ') || 'Patient dataset'} · ${result.relationships?.subtype || completedSubtype(result)}`]}>
      {result.relationshipError ? (
        <WarningNotice label="Relationship evidence warnings">{result.relationshipError}</WarningNotice>
      ) : null}
      {(result.relationshipWarnings || result.relationships?.warnings || []).length ? (
        <WarningNotice label="Relationship evidence warnings">
          {(result.relationshipWarnings || result.relationships?.warnings || []).map((warning) => <p key={warning}>{warning}</p>)}
        </WarningNotice>
      ) : null}
      <InteractionNetwork
        result={result}
        scope={interactomeScope}
        onScopeChange={onInteractomeScopeChange}
        correlationEvidence={correlationEvidence}
        correlationGeneCount={correlationGeneCount}
      />
      <TfRegulatoryNetwork
        result={result}
        scope={tfScope}
        onScopeChange={onTfScopeChange}
        correlationEvidence={correlationEvidence}
        correlationGeneCount={correlationGeneCount}
      />
      {state.evidence.interactions ? (
        <InteractionEvidence
          result={result}
          state={state}
          scope={interactomeScope}
          correlationEvidence={correlationEvidence}
        />
      ) : null}
      {state.evidence.tf ? (
        <TfEvidence
          result={result}
          scope={tfScope}
          onScopeChange={onTfScopeChange}
          correlationEvidence={correlationEvidence}
          correlationGeneCount={correlationGeneCount}
        />
      ) : null}
    </WorkspaceBlock>
  );
}

function RnaRnaEvidence({ result }) {
  const rows = result?.relationships?.result?.rna_rna_interactions || [];
  return (
    <Section title="RNA-RNA Interactions" eyebrow="RNAInter / ENCORI / NPInter" action={<span className="row-count">{rows.length} rows</span>}>
      <DataTable
        rows={rows}
        columns={[
          { key: 'related_gene', label: 'RNA / gene' },
          { key: 'related_category', label: 'Type' },
          { key: 'evidence_sources', label: 'Sources' },
          {
            key: 'source_count',
            label: 'Evidence',
            render: (row) => (
              `${niceCount(row.source_count)}${row.evidence_sources ? ` (${row.evidence_sources})` : ''}`
            ),
          },
          { key: 'max_score', label: 'Score', render: (row) => niceR(row.max_score) },
        ]}
        empty="No RNA-RNA interaction evidence is available for this gene in the selected context."
      />
    </Section>
  );
}

function RnaProteinEvidence({ result }) {
  const rows = result?.relationships?.result?.rna_protein_interactions || [];
  return (
    <Section title="RNA-Protein Interactions" eyebrow="RNAInter / ENCORI / NPInter" action={<span className="row-count">{rows.length} rows</span>}>
      <DataTable
        rows={rows}
        columns={[
          { key: 'protein_gene', label: 'Protein gene' },
          { key: 'protein_category', label: 'Protein category' },
          { key: 'evidence_class', label: 'Evidence class', render: (row) => rnaProteinEdgeClass(row) },
          { key: 'evidence_sources', label: 'Sources' },
          { key: 'evidence_summary', label: 'Evidence detail' },
          { key: 'evidence_count', label: 'Evidence', render: (row) => niceCount(row.evidence_count) },
          { key: 'max_score', label: 'Score', render: (row) => niceR(row.max_score) },
        ]}
        empty="No RNA-protein interaction evidence is available for this gene in the selected context."
      />
    </Section>
  );
}

function ProteinProductEvidence({ result }) {
  const rows = result?.relationships?.result?.protein_products || [];
  return (
    <Section title="Protein Product" eyebrow="TCGA protein matrix" action={<span className="row-count">{rows.length} rows</span>}>
      <DataTable
        rows={rows}
        columns={[
          { key: 'gene_symbol', label: 'Gene' },
          { key: 'protein_name', label: 'Protein product' },
          { key: 'source', label: 'Source' },
        ]}
        empty="This gene is not mapped to a TCGA protein feature."
      />
    </Section>
  );
}

function ProteinPpiEvidence({ result }) {
  const rows = result?.relationships?.result?.protein_protein_interactions || [];
  return (
    <Section title="Protein-Protein Interactions" eyebrow="STRING / IntAct" action={<span className="row-count">{rows.length} rows</span>}>
      <DataTable
        rows={rows}
        columns={[
          { key: 'related_gene', label: 'Gene' },
          { key: 'evidence_source', label: 'Source' },
          { key: 'support_type', label: 'Support', render: (row) => <Pill tone={row.support_type === 'physical' || row.support_type === 'experimental' ? 'good' : 'neutral'}>{row.support_type || 'NA'}</Pill> },
          { key: 'interaction_score', label: 'Score', render: (row) => niceR(row.interaction_score) },
          { key: 'evidence_count', label: 'Evidence', render: (row) => niceCount(row.evidence_count) },
          { key: 'related_protein_valid_value_count', label: 'Protein n', render: (row) => niceCount(row.related_protein_valid_value_count) },
        ]}
        empty="No protein-protein interaction evidence is available for this protein in the TCGA protein context."
      />
    </Section>
  );
}

function ProteinRnaEvidence({ result }) {
  const rows = result?.relationships?.result?.protein_rna_interactions || [];
  return (
    <Section title="Protein-RNA Interactions" eyebrow="RNAInter / ENCORI / NPInter" action={<span className="row-count">{rows.length} rows</span>}>
      <DataTable
        rows={rows}
        columns={[
          { key: 'rna_symbol', label: 'RNA / gene' },
          { key: 'protein_category', label: 'Protein category' },
          { key: 'evidence_class', label: 'Evidence class', render: (row) => rnaProteinEdgeClass(row) },
          { key: 'rna_category', label: 'RNA type' },
          { key: 'evidence_sources', label: 'Sources' },
          { key: 'evidence_summary', label: 'Evidence detail' },
          { key: 'evidence_count', label: 'Evidence', render: (row) => niceCount(row.evidence_count) },
          { key: 'max_score', label: 'Score', render: (row) => niceR(row.max_score) },
          { key: 'rna_gene_valid_value_count', label: 'RNA n', render: (row) => niceCount(row.rna_gene_valid_value_count) },
        ]}
        empty="No protein-RNA interaction evidence is available for this protein in the selected context."
      />
    </Section>
  );
}

function TfEvidence({
  result,
  scope,
  onScopeChange,
  correlationEvidence,
  correlationGeneCount,
}) {
  const evidenceItems = scopedEvidenceItems(result, correlationEvidence, scope);
  const inputGeneCount = result?.correlation?.request?.target_items?.length
    || scopedEvidenceItems(result, null, 'input').length
    || 1;
  const regulators = scopedRelationshipRows(evidenceItems, 'knocktf_regulators');
  const targets = scopedRelationshipRows(evidenceItems, 'knocktf_targets');
  const chipAtlasRegulators = scopedRelationshipRows(evidenceItems, 'chip_atlas_regulators');
  const chipAtlasTargets = scopedRelationshipRows(evidenceItems, 'chip_atlas_targets');
  const showSourceGene = scope === 'correlation'
    || result?.correlation?.request?.target_type === 'signature';
  const correlationColumns = showSourceGene
    ? [
        { key: 'source_gene', label: scope === 'correlation' ? 'Correlation gene' : 'Input gene' },
        ...(scope === 'correlation'
          ? [
              { key: 'source_gene_r', label: 'Gene r', render: (row) => <EffectCell value={row.source_gene_r} /> },
              { key: 'source_gene_fdr', label: 'Gene FDR', render: (row) => niceP(row.source_gene_fdr) },
            ]
          : []),
      ]
    : [];
  const TableComponent = showSourceGene ? PaginatedDataTable : DataTable;
  return (
    <Section
      title="TF Regulation"
      eyebrow={scope === 'correlation' ? 'KnockTF / ChIP-Atlas evidence for top correlation genes' : 'KnockTF / ChIP-Atlas'}
      action={
        <div className="section-filter">
          <span className="row-count">{niceCount(regulators.length + targets.length + chipAtlasRegulators.length + chipAtlasTargets.length)} rows</span>
          <EvidenceScopeControl
            noun="TF evidence"
            value={scope}
            onChange={onScopeChange}
            correlationGeneCount={correlationGeneCount}
            inputGeneCount={inputGeneCount}
          />
        </div>
      }
    >
      {scope === 'correlation' && correlationEvidence?.loading ? (
        <div className="alert">Loading TF evidence for the top correlation genes...</div>
      ) : null}
      {scope === 'correlation' && correlationEvidence?.error ? (
        <WarningNotice>{correlationEvidence.error}</WarningNotice>
      ) : null}
      {scope === 'correlation' ? (
        <InfoNotice label="About this analysis">
          Correlation-gene mode queries KnockTF and ChIP-Atlas for the top genes ranked by absolute correlation with the input target score. Mutation and stage filters affect which genes are selected; relationship rows remain dataset/subtype contextual.
        </InfoNotice>
      ) : null}
      <InfoNotice label="About this analysis">
        KnockTF reports expression effects after TF perturbation. ChIP-Atlas reports ChIP binding near the target TSS (hg38, ±5 kb) and does not establish activation, repression, or breast-cancer-subtype specificity.
      </InfoNotice>
      <div className="split-tables">
        <div className="subtable-block">
          <span className="subtable-title">KnockTF regulators of query gene</span>
          <TableComponent
            rows={regulators}
            columns={[
              ...correlationColumns,
              { key: 'regulator_tf', label: 'Regulator TF' },
              { key: 'evidence_count', label: 'Evidence', render: (row) => niceCount(row.evidence_count) },
              { key: 'best_corrected_p', label: 'Best FDR', render: (row) => niceP(row.best_corrected_p) },
              { key: 'mean_log2fc', label: 'Mean log2FC', render: (row) => niceR(row.mean_log2fc) },
            ]}
            empty={scope === 'correlation'
              ? 'No KnockTF regulators were found for the selected correlation genes.'
              : 'No KnockTF regulators found for this gene in the selected context.'}
          />
        </div>
        <div className="subtable-block">
          <span className="subtable-title">KnockTF targets of query TF</span>
          <TableComponent
            rows={targets}
            columns={[
              ...correlationColumns,
              { key: 'regulated_gene', label: 'Regulated gene' },
              { key: 'evidence_count', label: 'Evidence', render: (row) => niceCount(row.evidence_count) },
              { key: 'best_corrected_p', label: 'Best FDR', render: (row) => niceP(row.best_corrected_p) },
              { key: 'mean_log2fc', label: 'Mean log2FC', render: (row) => niceR(row.mean_log2fc) },
            ]}
            empty={scope === 'correlation'
              ? 'None of the selected correlation genes are recorded as TFs with KnockTF targets.'
              : 'This input gene is not recorded as a TF with KnockTF targets.'}
          />
        </div>
        <div className="subtable-block">
          <span className="subtable-title">ChIP-Atlas regulators binding near query TSS</span>
          <TableComponent
            rows={chipAtlasRegulators}
            columns={[
              ...correlationColumns,
              { key: 'regulator_tf', label: 'Binding TF / protein' },
              { key: 'supporting_experiment_count', label: 'Experiments', render: (row) => niceCount(row.supporting_experiment_count) },
              { key: 'mean_positive_binding_score', label: 'Mean + score', render: (row) => niceR(row.mean_positive_binding_score) },
              { key: 'max_binding_score', label: 'Max score', render: (row) => niceR(row.max_binding_score) },
            ]}
            empty="No imported ChIP-Atlas antigen has binding evidence near this gene's TSS in the selected context."
          />
        </div>
        <div className="subtable-block">
          <span className="subtable-title">ChIP-Atlas targets bound by query antigen</span>
          <TableComponent
            rows={chipAtlasTargets}
            columns={[
              ...correlationColumns,
              { key: 'regulated_gene', label: 'Potential target' },
              { key: 'supporting_experiment_count', label: 'Experiments', render: (row) => niceCount(row.supporting_experiment_count) },
              { key: 'mean_positive_binding_score', label: 'Mean + score', render: (row) => niceR(row.mean_positive_binding_score) },
              { key: 'max_binding_score', label: 'Max score', render: (row) => niceR(row.max_binding_score) },
            ]}
            empty="This gene is not an antigen in the imported ChIP-Atlas Target Genes snapshot or has no retained targets."
          />
        </div>
      </div>
    </Section>
  );
}

function DrugEvidence({ result, state }) {
  const rows = mergeDirections(result?.correlation?.result?.gene_drug, state.fdrFilter, state.supportFilter);
  const effectDistribution = result?.correlation?.result?.gene_drug?.effect_distribution || {};
  return (
    <Section
      id="evidence-sensitivity"
      title="CCLE AUC"
      scope={[cellAnalysisScope(result.correlation), 'Paired sample size reported per drug']}
      eyebrow="Drug sensitivity"
      confidence={result?.correlation?.result?.gene_drug?.confidence}
      action={<span className="row-count">{rows.length} rows · {niceCount(effectDistribution.total_drug_count || 0)} tested</span>}
    >
      <DrugEffectRankChart distribution={effectDistribution} highlightRows={rows} />
      <DataTable
        rows={rows}
        columns={[
          { key: 'name', label: 'Drug', render: (row) => <DrugName row={row} name={row.name} /> },
          {
            key: 'direction',
            label: 'AUC pattern',
            render: (row) => <Pill tone={row.r < 0 ? 'good' : 'warn'}>{row.r < 0 ? 'lower AUC' : 'higher AUC'}</Pill>,
          },
          { key: 'r', label: 'Effect', render: (row) => <EffectCell value={row.r} /> },
          { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
          { key: 'n', label: 'n', render: (row) => niceCount(row.n) },
          { key: 'support', label: 'Support', render: (row) => <SupportCell row={row} /> },
          { key: 'fda_status', label: 'FDA', render: (row) => <FdaStatusCell result={result} drug={row.name} /> },
        ]}
      />
    </Section>
  );
}

function DrugEffectRankChart({ distribution, highlightRows = [] }) {
  const scores = (distribution?.scores || []).map((score) => Number(score)).filter(Number.isFinite);
  if (!scores.length) {
    return <div className="empty-visual">CCLE drug effect distribution is not available for this query.</div>;
  }

  const width = 940;
  const height = 390;
  const left = 64;
  const right = 32;
  const top = 24;
  const bottom = 190;
  const plotWidth = width - left - right;
  const plotHeight = bottom - top;
  const minScore = Math.min(-0.05, ...scores);
  const maxScore = Math.max(0.05, ...scores);
  const scoreSpan = maxScore - minScore || 1;
  const yScale = (score) => bottom - ((score - minScore) / scoreSpan) * plotHeight;
  const xScale = (index) => left + (scores.length === 1 ? 0.5 : index / (scores.length - 1)) * plotWidth;
  const zeroY = yScale(0);
  const negativePath = [];
  const positivePath = [];
  scores.forEach((score, index) => {
    const x = xScale(index);
    const y = yScale(score);
    const segment = `M${x.toFixed(2)} ${zeroY.toFixed(2)}V${y.toFixed(2)}`;
    if (score < 0) {
      negativePath.push(segment);
    } else {
      positivePath.push(segment);
    }
  });

  const highlightedDrugNames = new Set(
    highlightRows
      .filter((row) => row.breast_cancer_drug)
      .map((row) => normalizeDrugName(row.name)),
  );
  const breastCancerDrugs = (distribution?.breast_cancer_drugs || [])
    .map((drug) => ({
      ...drug,
      highlighted: highlightedDrugNames.has(normalizeDrugName(drug.name)),
    }))
    .filter((drug) => Number.isFinite(Number(drug.r)) && Number.isFinite(Number(drug.index)))
    .sort((a, b) => Number(a.index) - Number(b.index));
  const labelLaneCount = 5;
  const labelLaneGap = 24;
  const labelStartY = bottom + 30;
  const minimumLabelGap = 112;
  const lastXByLane = Array(labelLaneCount).fill(Number.NEGATIVE_INFINITY);
  const labeledBreastCancerDrugs = breastCancerDrugs.map((drug) => {
    const x = xScale(Number(drug.index));
    let lane = lastXByLane.findIndex((lastX) => x - lastX >= minimumLabelGap);
    if (lane < 0) {
      lane = lastXByLane.indexOf(Math.min(...lastXByLane));
    }
    lastXByLane[lane] = x;
    return {
      ...drug,
      x,
      labelY: labelStartY + lane * labelLaneGap,
    };
  });
  const highlightedBreastCancerDrugs = breastCancerDrugs.filter((drug) => drug.highlighted);
  const otherBreastCancerDrugs = breastCancerDrugs.filter((drug) => !drug.highlighted);
  const strongestLowerAuc = highlightedBreastCancerDrugs
    .filter((drug) => Number.isFinite(Number(drug.r)) && Number(drug.r) < 0)
    .sort((a, b) => Number(a.r) - Number(b.r))[0];
  const strongestHigherAuc = highlightedBreastCancerDrugs
    .filter((drug) => Number.isFinite(Number(drug.r)) && Number(drug.r) > 0)
    .sort((a, b) => Number(b.r) - Number(a.r))[0];

  return (
    <div className="drug-effect-rank-panel">
      <div className="dependency-rank-summary">
        <span>All tested CCLE drugs ranked by Effect</span>
        <strong>
          {niceCount(highlightedBreastCancerDrugs.length)} current-result drugs · {niceCount(otherBreastCancerDrugs.length)} other breast-cancer drugs
        </strong>
      </div>
      <div className="drug-effect-rank-legend" aria-label="Breast-cancer drug label legend">
        <span><i className="drug-effect-rank-key drug-effect-rank-key--matched" />Current search result</span>
        <span><i className="drug-effect-rank-key drug-effect-rank-key--other" />Other breast-cancer drugs with CCLE AUC</span>
      </div>
      <div className="visual-shell dependency-rank-shell drug-effect-rank-shell">
        <svg className="chart-svg dependency-rank-svg" viewBox={`0 0 ${width} ${height}`} role="img" aria-label="CCLE drug effect rank distribution">
          <line className="chart-grid-line" x1={left} x2={width - right} y1={zeroY} y2={zeroY} />
          {[minScore, 0, maxScore].map((tick) => {
            const y = yScale(tick);
            return (
              <g key={tick}>
                <line className="chart-grid-line chart-grid-line--soft" x1={left} x2={width - right} y1={y} y2={y} />
                <text className="chart-axis-text" x={left - 12} y={y + 4} textAnchor="end">
                  {niceR(tick)}
                </text>
              </g>
            );
          })}
          <line className="axis-line" x1={left} x2={width - right} y1={bottom} y2={bottom} />
          <line className="axis-line" x1={left} x2={left} y1={top} y2={bottom} />
          <path className="dependency-rank-bars dependency-rank-bars--negative" d={negativePath.join(' ')} vectorEffect="non-scaling-stroke" />
          <path className="dependency-rank-bars dependency-rank-bars--positive" d={positivePath.join(' ')} vectorEffect="non-scaling-stroke" />
          {labeledBreastCancerDrugs.map((drug) => {
            const score = Number(drug.r);
            const index = Number(drug.index);
            const styleSuffix = drug.highlighted ? 'matched' : 'other';
            return (
              <g key={`${drug.name}-${index}`}>
                <line
                  className={`drug-effect-rank-breast-drug drug-effect-rank-breast-drug--${styleSuffix}`}
                  x1={drug.x}
                  x2={drug.x}
                  y1={zeroY}
                  y2={yScale(score)}
                />
                <line
                  className={`drug-effect-rank-label-guide drug-effect-rank-label-guide--${styleSuffix}`}
                  x1={drug.x}
                  x2={drug.x}
                  y1={bottom + 4}
                  y2={drug.labelY - 11}
                />
                <text
                  className={`drug-effect-rank-label drug-effect-rank-label--${styleSuffix}`}
                  x={drug.x}
                  y={drug.labelY}
                  textAnchor="middle"
                >
                  {compactDrugChartLabel(drug.name)}
                </text>
                <title>{`${drug.name}: Effect ${niceR(score)}, FDR ${niceP(drug.fdr)} · ${drug.highlighted ? 'current search result' : 'other breast-cancer drug with CCLE AUC'}`}</title>
              </g>
            );
          })}
          <text className="chart-axis-label" transform={`rotate(-90 18 ${(top + bottom) / 2})`} x="18" y={(top + bottom) / 2} textAnchor="middle">
            Expression–AUC correlation (r)
          </text>
          <text className="chart-axis-label" x={left} y={height - 38} textAnchor="start">
            Lower AUC association
          </text>
          <text className="chart-axis-label" x={width - right} y={height - 38} textAnchor="end">
            Higher AUC association
          </text>
          <text className="chart-axis-label" x={left + plotWidth / 2} y={height - 16} textAnchor="middle">
            Drugs ranked from negative to positive effect ({niceCount(distribution.total_drug_count || scores.length)} drugs)
          </text>
        </svg>
      </div>
      <InfoNotice label="About this analysis">
        Labels include every breast-cancer drug that has a CCLE AUC correlation in this panel; drugs without a CCLE AUC value cannot be positioned on the effect axis.
      </InfoNotice>
      {(strongestLowerAuc || strongestHigherAuc) ? (
        <div className="drug-effect-rank-notes">
          {strongestLowerAuc ? <span>Lowest highlighted: {strongestLowerAuc.name} ({niceR(strongestLowerAuc.r)})</span> : null}
          {strongestHigherAuc ? <span>Highest highlighted: {strongestHigherAuc.name} ({niceR(strongestHigherAuc.r)})</span> : null}
        </div>
      ) : null}
    </div>
  );
}

function DependencyRankChart({ distribution }) {
  const query = distribution?.query || null;
  const rawScores = distribution?.scores || (distribution?.genes || []).map((row) => row.median_chronos_score);
  const scores = rawScores.map((score) => Number(score)).filter(Number.isFinite);
  const totalGenes = distribution?.total_gene_count || scores.length;
  if (!scores.length) {
    return <div className="empty-visual">DepMap gene-level Chronos rank distribution is not available for this subtype.</div>;
  }

  const width = 940;
  const height = 260;
  const left = 62;
  const right = 32;
  const top = 26;
  const bottom = 196;
  const plotWidth = width - left - right;
  const plotHeight = bottom - top;
  const minScore = Math.min(-0.05, ...scores);
  const maxScore = Math.max(0.05, ...scores);
  const scoreSpan = maxScore - minScore || 1;
  const yScale = (score) => bottom - ((score - minScore) / scoreSpan) * plotHeight;
  const xScale = (index) => left + (scores.length === 1 ? 0.5 : index / (scores.length - 1)) * plotWidth;
  const zeroY = yScale(0);
  const negativePath = [];
  const positivePath = [];
  let queryIndex = Number.isInteger(distribution?.query_index) ? distribution.query_index : -1;
  if (queryIndex < 0 && Array.isArray(distribution?.genes)) {
    queryIndex = distribution.genes.findIndex((row) => row.is_query);
  }

  scores.forEach((score, index) => {
    if (!Number.isFinite(score)) return;
    const x = xScale(index);
    const y = yScale(score);
    const segment = `M${x.toFixed(2)} ${zeroY.toFixed(2)}V${y.toFixed(2)}`;
    if (score < 0) {
      negativePath.push(segment);
    } else {
      positivePath.push(segment);
    }
  });

  const queryScore = Number(query?.median_chronos_score);
  const hasQuery = queryIndex >= 0 && Number.isFinite(queryScore);
  const queryX = hasQuery ? xScale(queryIndex) : null;
  const queryY = hasQuery ? yScale(queryScore) : null;
  const queryLabelAnchor = queryX < left + 120 ? 'start' : queryX > width - right - 120 ? 'end' : 'middle';
  const queryLabelX = hasQuery ? Math.min(width - right, Math.max(left, queryX)) : left;
  const queryLabelY = hasQuery && queryScore < 0 ? Math.min(height - 36, queryY + 24) : Math.max(18, (queryY || top) - 12);
  const dependencyRank = query?.rank_negative_to_positive;
  const positionPercent = hasQuery ? `${(Number(query.position_from_negative || 0) * 100).toFixed(1)}%` : 'NA';

  return (
    <div className="dependency-rank-panel">
      <div className="dependency-rank-summary">
        <span>{distribution.subtype || 'All'} subtype context</span>
        {hasQuery ? (
          <strong>
            {query.query_gene}: median {niceR(queryScore)} · rank {niceCount(dependencyRank)} / {niceCount(totalGenes)} from most negative
          </strong>
        ) : (
          <strong>Query gene is not present in this DepMap subtype distribution.</strong>
        )}
      </div>
      <div className="visual-shell dependency-rank-shell">
        <svg className="chart-svg dependency-rank-svg" viewBox={`0 0 ${width} ${height}`} role="img" aria-label="DepMap Chronos gene rank distribution">
          <line className="chart-grid-line" x1={left} x2={width - right} y1={zeroY} y2={zeroY} />
          {[minScore, 0, maxScore].map((tick) => {
            const y = yScale(tick);
            return (
              <g key={tick}>
                <line className="chart-grid-line chart-grid-line--soft" x1={left} x2={width - right} y1={y} y2={y} />
                <text className="chart-axis-text" x={left - 12} y={y + 4} textAnchor="end">
                  {niceR(tick)}
                </text>
              </g>
            );
          })}
          <line className="axis-line" x1={left} x2={width - right} y1={bottom} y2={bottom} />
          <line className="axis-line" x1={left} x2={left} y1={top} y2={bottom} />
          <path className="dependency-rank-bars dependency-rank-bars--negative" d={negativePath.join(' ')} vectorEffect="non-scaling-stroke" />
          <path className="dependency-rank-bars dependency-rank-bars--positive" d={positivePath.join(' ')} vectorEffect="non-scaling-stroke" />
          {hasQuery ? (
            <>
              <line className="dependency-rank-query-guide" x1={queryX} x2={queryX} y1={top} y2={bottom} />
              <line className="dependency-rank-query-bar" x1={queryX} x2={queryX} y1={zeroY} y2={queryY} />
              <circle className="dependency-rank-query-dot" cx={queryX} cy={queryY} r="4.5" />
              <text className="chart-label dependency-rank-query-label" x={queryLabelX} y={queryLabelY} textAnchor={queryLabelAnchor}>
                {query.query_gene} · {positionPercent} from negative edge
              </text>
            </>
          ) : null}
          <text className="chart-axis-label" x={left} y={height - 28} textAnchor="start">
            More negative / stronger dependency
          </text>
          <text className="chart-axis-label" x={width - right} y={height - 28} textAnchor="end">
            More positive / weaker dependency
          </text>
          <text className="chart-axis-label" x={left + plotWidth / 2} y={height - 8} textAnchor="middle">
            Gene rank from most negative to most positive ({niceCount(totalGenes)} genes)
          </text>
          <text
            className="chart-axis-label"
            x="18"
            y={(top + bottom) / 2}
            textAnchor="middle"
            transform={`rotate(-90 18 ${(top + bottom) / 2})`}
          >
            Median Chronos score
          </text>
        </svg>
      </div>
    </div>
  );
}

function DependencyEvidence({ result, inputGene = '' }) {
  const signatureItems = result?.correlation?.request?.target_type === 'signature'
    ? (result.inputEvidenceItems || []).filter((item) => item.relationships)
    : [];
  if (signatureItems.length) {
    return (
      <>
        {signatureItems.map((item) => (
          <DependencyEvidence
            key={`dependency-${item.gene}`}
            result={{ relationships: item.relationships }}
            inputGene={item.gene}
          />
        ))}
      </>
    );
  }
  const dependency = result?.relationships?.result?.depmap_dependency || {};
  const summaryRows = dependency.summary || [];
  const cellLineRows = dependency.cell_lines || [];
  const rankDistribution = dependency.rank_distribution || {};
  return (
    <Section
      title={inputGene ? `CRISPR Dependency · ${inputGene}` : 'CRISPR Dependency'}
      scope={[`Analysis · DepMap · ${result?.relationships?.ccle_subtype === 'All' ? 'All cell-line subtypes' : `${result?.relationships?.ccle_subtype || 'Context unavailable'} (cell-line proxy)`}`, 'Comparison · All breast-cancer lines retained in summary']}
      eyebrow="DepMap Chronos"
      action={<span className="row-count">{cellLineRows.length} cell lines</span>}
    >
      <DependencyRankChart distribution={rankDistribution} />
      <div className="split-tables">
        <DataTable
          rows={summaryRows}
          columns={[
            { key: 'subtype', label: 'Subtype' },
            { key: 'cell_line_count', label: 'Lines', render: (row) => niceCount(row.cell_line_count) },
            { key: 'median_chronos_score', label: 'Median', render: (row) => niceR(row.median_chronos_score) },
            { key: 'min_chronos_score', label: 'Lowest', render: (row) => niceR(row.min_chronos_score) },
            { key: 'dependent_cell_line_count', label: 'Dependent', render: (row) => niceCount(row.dependent_cell_line_count) },
            { key: 'dependency_fraction', label: 'Fraction', render: (row) => nicePercent(row.dependency_fraction) },
          ]}
          empty="No DepMap Chronos summary is available for this gene."
        />
        <DataTable
          rows={cellLineRows}
          columns={[
            { key: 'cell_line_display_name', label: 'Cell line' },
            { key: 'subtype', label: 'Subtype' },
            { key: 'dependency_raw_subtype', label: 'DepMap subtype' },
            { key: 'chronos_score', label: 'Chronos', render: (row) => niceR(row.chronos_score) },
            {
              key: 'dependency_tier',
              label: 'Tier',
              render: (row) => (
                <Pill tone={row.dependency_tier === 'strong_dependency' ? 'good' : row.dependency_tier === 'dependency' ? 'warn' : 'muted'}>
                  {row.dependency_tier || 'NA'}
                </Pill>
              ),
            },
          ]}
          empty="No DepMap Chronos cell-line scores are available for this gene."
        />
      </div>
    </Section>
  );
}

function CompactList({ items = [], limit = 4 }) {
  const visible = items.slice(0, limit);
  const hidden = Math.max(0, items.length - visible.length);
  if (!visible.length) return 'NA';
  return (
    <span>
      {visible.join(', ')}
      {hidden ? <span className="drug-list-more"> +{hidden}</span> : null}
    </span>
  );
}

function CytokineResponseEvidence({ result, inputGene = '' }) {
  const signatureItems = result?.correlation?.request?.target_type === 'signature'
    ? (result.inputEvidenceItems || []).filter((item) => item.relationships)
    : [];
  if (signatureItems.length) {
    return (
      <>
        {signatureItems.map((item) => (
          <CytokineResponseEvidence
            key={`cytosig-${item.gene}`}
            result={{ relationships: item.relationships }}
            inputGene={item.gene}
          />
        ))}
      </>
    );
  }

  const response = result?.relationships?.result?.cytosig_cytokine_response || {};
  const summary = response.summary || {};
  const upregulated = response.upregulated || [];
  const downregulated = response.downregulated || [];
  const targetGene = inputGene || summary.target_gene || result?.gene || '';
  const columns = [
    { key: 'cytokine', label: 'Cytokine / factor' },
    { key: 'signature_score', label: 'Signature score', render: (row) => <EffectCell value={row.signature_score} /> },
    { key: 'evidence_class', label: 'Evidence', render: () => 'Consensus signature' },
    { key: 'context_scope', label: 'Context', render: () => 'Generic human' },
  ];

  return (
    <Section
      title={targetGene ? `Cytokine Response · ${targetGene}` : 'Cytokine Response'}
      scope={[REFERENCE_SCOPE, 'Generic human perturbation signatures']}
      eyebrow="OmniPath / CytoSig"
      action={<span className="row-count">{niceCount(summary.matched_cytokine_count || 0)} cytokines</span>}
    >
      <InfoNotice label="About this analysis">
        CytoSig score is a composite differential-expression signature after cytokine perturbation; its sign indicates the response direction. It is a generic human consensus across experiments—not a p-value, dose-response estimate, or breast-cancer/subtype-specific observation. Source:{' '}
        <a href="https://omnipathdb.org/info" target="_blank" rel="noreferrer">OmniPath / CytoSig</a>.
      </InfoNotice>
      <div className="split-tables">
        <div className="subtable-block">
          <span className="subtable-title">Higher expression in the consensus signature</span>
          <DataTable
            rows={upregulated}
            columns={columns}
            empty={`No positive CytoSig signature is available for ${targetGene || 'this gene'}.`}
          />
        </div>
        <div className="subtable-block">
          <span className="subtable-title">Lower expression in the consensus signature</span>
          <DataTable
            rows={downregulated}
            columns={columns}
            empty={`No negative CytoSig signature is available for ${targetGene || 'this gene'}.`}
          />
        </div>
      </div>
    </Section>
  );
}

function AnnotationEvidence({ result, state }) {
  const defaultTargetView = state.targetModality === 'protein_expression' ? 'protein' : 'rna_gene';
  const targetChoiceKey = `${result?.gene || 'query'}:${state.targetModality}`;
  const [targetViewChoices, setTargetViewChoices] = useState({});
  const targetViews = result?.druggability?.result?.target_views || {};
  const selectedTargetView = targetViewChoices[targetChoiceKey] || defaultTargetView;
  const effectiveTargetView = targetViews[selectedTargetView]
    ? selectedTargetView
    : (targetViews[defaultTargetView] ? defaultTargetView : 'rna_gene');
  const activeView = targetViews[effectiveTargetView] || result?.druggability?.result || {};
  const genes = activeView.genes || [];
  const pathways = activeView.pathways || [];
  const targetViewLabel = effectiveTargetView === 'protein' ? 'Protein product' : 'RNA / gene';
  const geneColumns = [
    { key: 'gene_symbol', label: effectiveTargetView === 'protein' ? 'Gene' : 'Gene / RNA' },
    ...(effectiveTargetView === 'protein'
      ? [{ key: 'protein_products', label: 'Protein product', render: (row) => <CompactList items={row.protein_products || []} /> }]
      : []),
    { key: 'interaction_tier', label: 'Tier', render: (row) => row.interaction_tier || 'none' },
    { key: 'approved_antineoplastic_drug_count', label: 'Approved', render: (row) => niceCount(row.approved_antineoplastic_drug_count) },
    { key: 'breast_cancer_drug_count', label: 'Breast ca.', render: (row) => niceCount(row.breast_cancer_drug_count || 0) },
    { key: 'drugs', label: 'Drugs', render: (row) => <DrugNameList row={row} /> },
    { key: 'prognosis', label: 'Prognosis', render: (row) => <PrognosisCell result={result} gene={row.gene_symbol} /> },
    { key: 'fda_drugs', label: 'FDA-verified drugs', render: (row) => <GeneFdaDrugCell result={result} gene={row.gene_symbol} /> },
  ];
  const pathwayColumns = [
    { key: 'pathway_name', label: 'Pathway' },
    {
      key: 'matched_genes',
      label: effectiveTargetView === 'protein' ? 'Protein target genes' : 'Matched genes',
      render: (row) => <CompactList items={row.matched_genes || []} />,
    },
    { key: 'interaction_tier', label: 'Tier', render: (row) => row.interaction_tier || 'none' },
    { key: 'approved_antineoplastic_drug_count', label: 'Approved', render: (row) => niceCount(row.approved_antineoplastic_drug_count) },
    { key: 'breast_cancer_drug_count', label: 'Breast ca.', render: (row) => niceCount(row.breast_cancer_drug_count || 0) },
    { key: 'drugs', label: 'Drugs', render: (row) => <DrugNameList row={row} /> },
  ];
  return (
    <Section
      title="DGIdb"
      scope={[REFERENCE_SCOPE, 'Prognosis annotations retain their own cohort context']}
      eyebrow="Interaction annotations"
      action={(
        <div className="section-filter">
          <span className="row-count">{targetViewLabel}</span>
          <label htmlFor="dgidb-target-view">
            <span>Target</span>
            <select
              id="dgidb-target-view"
              value={effectiveTargetView}
              onChange={(event) => setTargetViewChoices((current) => ({
                ...current,
                [targetChoiceKey]: event.target.value,
              }))}
            >
              <option value="rna_gene">RNA / gene</option>
              <option value="protein">Protein product</option>
            </select>
          </label>
        </div>
      )}
    >
      {result.annotationError ? <WarningNotice label="Annotation warnings">{result.annotationError}</WarningNotice> : null}
      <InfoNotice label="About this analysis">
        Prognosis is an exploratory, unadjusted cohort-specific survival screen. FDA-verified drug links require an exact normalized Drugs@FDA brand or ingredient match; unmatched names remain unknown.
      </InfoNotice>
      <div className="split-tables">
        <DataTable
          rows={genes.slice(0, 12)}
          columns={geneColumns}
          empty={`No DGIdb ${targetViewLabel.toLowerCase()} target annotations are available for this query.`}
        />
        <DataTable
          rows={pathways.slice(0, 12)}
          columns={pathwayColumns}
          empty={`No DGIdb ${targetViewLabel.toLowerCase()} pathway annotations are available for this query.`}
        />
      </div>
    </Section>
  );
}

function TherapeuticWorkspace({ result, state }) {
  return (
    <WorkspaceBlock title="Treatment and Therapeutic Context" eyebrow="Perturbation, actionability, and dependency evidence" scope={[cellAnalysisScope(result.correlation), REFERENCE_SCOPE]}>
      {state.evidence.cytokines ? <CytokineResponseEvidence result={result} /> : null}
      {state.evidence.annotations ? <AnnotationEvidence result={result} state={state} /> : null}
      {state.evidence.drugs ? <DrugEvidence result={result} state={state} /> : null}
      {state.evidence.dependency ? <DependencyEvidence result={result} /> : null}
    </WorkspaceBlock>
  );
}

function EmptyState({ queryMode }) {
  return (
    <div className="empty-state">
      <span className="eyebrow">Ready</span>
      <h2>
        {queryMode === 'multi'
          ? 'Enter two or more targets to analyze their shared properties'
          : 'Select one target and run analysis'}
      </h2>
    </div>
  );
}

function GuidePage({ setActivePage }) {
  return (
    <section className="workspace guide-page">
      <header className="workspace-header guide-header">
        <div>
          <span className="eyebrow">{PLATFORM_NAME}</span>
          <h2>Integrated multi-omics evidence for breast cancer research</h2>
        </div>
        <div className="header-actions">
          <button type="button" className="secondary-button" onClick={() => setActivePage('browse')}>
            Browse
          </button>
          <button type="button" className="primary-button guide-primary-action" onClick={() => setActivePage('search-single')}>
            Search by single target
          </button>
        </div>
      </header>

      <div className="guide-grid">
        <Section title="Purpose" eyebrow="What this site provides">
          <p className="guide-copy">
            This platform helps researchers explore gene-level evidence across breast cancer datasets and molecular subtypes. It combines patient expression, protein expression, pathway activity, interaction evidence, drug annotations, CCLE drug-response associations, and DepMap Chronos dependency summaries.
          </p>
          <div className="guide-list">
            <span>Identify genes or proteins that are unusually high or low within a selected subtype.</span>
            <span>Inspect whether a gene is associated with phenotype, survival, pathways, interactions, drug sensitivity, and dependency evidence.</span>
            <span>Integrate patient, pathway, interaction, therapeutic, and dependency evidence when evaluating genes of interest.</span>
          </div>
        </Section>

        <Section title="Data Layers" eyebrow="Integrated evidence">
          <div className="guide-list">
            <span>TCGA and METABRIC: patient gene expression, clinical subtype, stage, and survival context.</span>
            <span>TCGA protein: protein-level target and pathway context where available.</span>
            <span>CCLE: breast cancer cell-line expression and drug AUC association.</span>
            <span>PRISM Repurposing 20Q2: secondary-screen drug AUC across retained breast cancer cell lines; lower AUC indicates greater sensitivity.</span>
            <span>FDA Drugs@FDA: official U.S. approval verification by exact normalized brand or active-ingredient matching; unmatched names remain unknown.</span>
            <span>DepMap Chronos: CRISPR gene-effect scores across breast cancer cell lines. CRISPR dependency probability and DEMETER2 RNAi are retained as separate supplemental layers.</span>
            <span>DGIdb, STRING, KnockTF, RNAInter, ENCORI, NPInter, IntAct: annotation and interaction evidence.</span>
            <span>OmniPath / CytoSig: generic human consensus gene-expression responses to cytokine, chemokine, and growth-factor perturbations.</span>
          </div>
        </Section>

        <Section title="Browse" eyebrow="Subtype overview">
          <p className="guide-copy">
            Browse is the recommended starting point when there is no specific gene yet. Select a subtype, dataset, and expression basis to review subtype composition, high/low expression genes, and strongest/weakest dependency genes.
          </p>
          <div className="guide-list">
            <span>Pie charts show subtype composition for TCGA, METABRIC, TCGA protein, CCLE, and DepMap.</span>
            <span>Expression rankings use subtype-level median expression or median protein abundance.</span>
            <span>Dependency rankings use subtype-level median Chronos score; more negative means stronger dependency.</span>
            <span>Clicking a gene opens the single-target Search workflow with the subtype context carried over.</span>
          </div>
          <button type="button" className="secondary-button" onClick={() => setActivePage('browse')}>
            Open Browse
          </button>
        </Section>

        <Section title="Search by single target" eyebrow="Target-level report">
          <p className="guide-copy">
            Enter one gene, RNA, or protein target to generate a focused report under the selected dataset, subtype, expression basis, correlation method, stage context, and survival endpoint.
          </p>
          <div className="guide-list">
            <span>Phenotype panels summarize expression distribution and median-split survival analysis.</span>
            <span>Correlation panels list associated genes, pathways, stage heatmaps, and enrichment-style pathway views.</span>
            <span>Stage/survival patient subtype, association patient subtype, and CCLE cell-line subtype can be selected independently in their respective control blocks.</span>
            <span>Interaction panels separate RNA-RNA, RNA-protein, protein-RNA, and protein-protein evidence.</span>
          </div>
          <button type="button" className="secondary-button" onClick={() => setActivePage('search-single')}>
            Open single-target search
          </button>
        </Section>

        <Section title="Search by multiple targets" eyebrow="Joint target-set analysis">
          <p className="guide-copy">
            Enter two to 200 gene, RNA, or protein targets to compare their patient-cohort profiles as one set without collapsing them into a single score.
          </p>
          <div className="guide-list">
            <span>Spearman similarity, hierarchical groups, medoids, and the pairwise matrix show similarity among the inputs.</span>
            <span>The interaction graph contains only resolved input targets and source-backed edges between them; profile similarity never creates an edge.</span>
            <span>Similar measured features are compared directly with every input target, with separate shared and target-specific views; pathways are tested for all inputs and each group.</span>
            <span>Drugs matched to at least two inputs are retained; CCLE lower-AUC associations and direct-target annotations remain separate evidence types.</span>
            <span>Shared ChIP-Atlas upstream TFs and downstream target genes supplement similar measured features. Full interaction/TF-network expansion, phenotype, and per-target relationship panels are intentionally omitted.</span>
          </div>
          <button type="button" className="secondary-button" onClick={() => setActivePage('search-multi')}>
            Open multiple-target search
          </button>
        </Section>

        <Section title="Therapeutic Evidence" eyebrow="Drug and dependency context">
          <div className="guide-list">
            <span>CytoSig lists cytokines associated with higher or lower expression of the query gene in a cross-experiment consensus response signature.</span>
            <span>DGIdb summarizes gene-drug annotation coverage and can be viewed as RNA/gene or protein-product target context.</span>
            <span>CCLE AUC uses expression-vs-drug-response correlation. Negative Effect means higher target expression is associated with lower AUC.</span>
            <span>DepMap Chronos ranks the query gene against all genes in the selected subtype context and shows whether it sits near the dependency side.</span>
            <span>Breast cancer drugs from the local annotation list are emphasized only when they appear in the displayed result rows.</span>
            <span>CytoSig signatures are generic human perturbation evidence; they are not breast-cancer-subtype-specific experiments, p-values, or dose-response estimates.</span>
          </div>
        </Section>

        <Section title="Interpretation" eyebrow="Guardrails">
          <div className="guide-list">
            <span>This is a research exploration portal, not a diagnostic, prognostic, or treatment-selection system.</span>
            <span>TCGA and METABRIC are browsed separately because their expression matrices are not jointly normalized.</span>
            <span>CCLE subtype labels are cell-line proxies and should not be treated as identical to patient subtype labels.</span>
            <span>Drug sensitivity associations are expression-AUC correlations, not proof of direct targeting or patient response.</span>
          </div>
        </Section>
      </div>
    </section>
  );
}

function BrowseGeneButton({ gene, onSelect }) {
  return (
    <button type="button" className="table-link-button" onClick={() => onSelect(gene)}>
      {gene}
    </button>
  );
}

function pieSlicePath(cx, cy, radius, startAngle, endAngle) {
  const startX = cx + radius * Math.cos(startAngle);
  const startY = cy + radius * Math.sin(startAngle);
  const endX = cx + radius * Math.cos(endAngle);
  const endY = cy + radius * Math.sin(endAngle);
  const largeArc = endAngle - startAngle > Math.PI ? 1 : 0;
  return `M${cx} ${cy}L${startX.toFixed(2)} ${startY.toFixed(2)}A${radius} ${radius} 0 ${largeArc} 1 ${endX.toFixed(2)} ${endY.toFixed(2)}Z`;
}

function SubtypePieCharts({ distributions = [], selectedSubtype }) {
  if (!distributions.length) return null;
  const cx = 88;
  const cy = 88;
  const radius = 70;
  return (
    <Section title="Subtype Composition" eyebrow="Samples with data in the selected source" scope="Comparison · All subtypes within this source and data type">
      <div className="browse-pie-grid">
        {distributions.map((distribution) => {
          const items = distribution.items || [];
          let angle = -Math.PI / 2;
          return (
            <div className="browse-pie-card" key={distribution.source_key || distribution.source}>
              <div className="browse-pie-card__head">
                <h3>{distribution.source}</h3>
                <span>{niceCount(distribution.total_count)} {distribution.sample_kind}</span>
              </div>
              <div className="browse-pie-card__body">
                <svg viewBox="0 0 176 176" className="browse-pie-svg" role="img" aria-label={`${distribution.source} subtype composition`}>
                  {items.map((item) => {
                    const fraction = Number(item.fraction || 0);
                    const start = angle;
                    const end = angle + fraction * Math.PI * 2;
                    angle = end;
                    const isSelected = selectedSubtype !== 'All' && item.subtype === selectedSubtype;
                    if (fraction >= 0.999) {
                      return (
                        <circle
                          key={item.subtype}
                          cx={cx}
                          cy={cy}
                          r={radius}
                          fill={SUBTYPE_COLORS[item.subtype] || '#94a3b8'}
                          stroke={isSelected ? '#111827' : '#ffffff'}
                          strokeWidth={isSelected ? 4 : 1.5}
                        >
                          <title>{`${item.subtype}: ${niceCount(item.count)} (${nicePercent(item.fraction)})`}</title>
                        </circle>
                      );
                    }
                    return (
                      <path
                        key={item.subtype}
                        d={pieSlicePath(cx, cy, radius, start, end)}
                        fill={SUBTYPE_COLORS[item.subtype] || '#94a3b8'}
                        stroke={isSelected ? '#111827' : '#ffffff'}
                        strokeWidth={isSelected ? 3.5 : 1.2}
                      >
                        <title>{`${item.subtype}: ${niceCount(item.count)} (${nicePercent(item.fraction)})`}</title>
                      </path>
                    );
                  })}
                </svg>
                <div className="browse-pie-legend">
                  {items.map((item) => (
                    <span className={item.subtype === selectedSubtype ? 'active' : ''} key={`${distribution.source}-${item.subtype}`}>
                      <i style={{ background: SUBTYPE_COLORS[item.subtype] || '#94a3b8' }} />
                      {shortSubtypeLabel(item.subtype)} {niceCount(item.count)}
                    </span>
                  ))}
                </div>
              </div>
            </div>
          );
        })}
      </div>
    </Section>
  );
}

function BrowseBoxplotPanel({ title, rows = [], valueLabel }) {
  const validRows = rows.filter((row) => ['minimum', 'q1', 'median', 'q3', 'maximum'].every((key) => hasFiniteMetric(row[key])));
  if (!validRows.length) return null;
  const longestLabel = Math.max(...validRows.map((row) => String(row.gene_symbol || '').length));
  const left = Math.min(230, Math.max(108, longestLabel * 8 + 22));
  const axisWidth = 620;
  const right = 44;
  const top = 24;
  const rowHeight = 26;
  const bottom = top + validRows.length * rowHeight;
  const height = bottom + 44;
  const width = left + axisWidth + right;
  const values = validRows.flatMap((row) => [row.minimum, row.q1, row.median, row.q3, row.maximum]);
  const [minX, maxX] = numericExtent(values, 0.06);
  const x = (value) => effectX(value, minX, maxX, left, axisWidth);
  const ticks = [minX, 0, maxX].filter((value, index, array) => index === 0 || Math.abs(value - array[index - 1]) > 1e-9);
  return (
    <div className="browse-boxplot-panel">
      <span className="subtable-title">{title}</span>
      <div className="visual-shell browse-boxplot-shell">
        <svg className="chart-svg browse-boxplot-svg" width={width} height={height} role="img" aria-label={`${title} horizontal boxplot`}>
          {ticks.map((tick) => {
            const tickX = x(tick);
            return (
              <g key={tick}>
                <line className="chart-grid-line" x1={tickX} x2={tickX} y1={top - 10} y2={bottom + 4} />
                <text className="chart-axis-text" x={tickX} y={height - 16} textAnchor="middle">
                  {niceR(tick)}
                </text>
              </g>
            );
          })}
          <line className="axis-line" x1={left} x2={left + axisWidth} y1={bottom + 4} y2={bottom + 4} />
          {validRows.map((row, index) => {
            const y = top + index * rowHeight + rowHeight / 2;
            return (
              <g key={`${title}-${row.gene_symbol}`}>
                <text className="chart-axis-text chart-axis-text--row" x={left - 10} y={y + 4} textAnchor="end">
                  {row.gene_symbol}
                </text>
                <line className="box-whisker" x1={x(row.minimum)} x2={x(row.maximum)} y1={y} y2={y} />
                <line className="box-cap" x1={x(row.minimum)} x2={x(row.minimum)} y1={y - 6} y2={y + 6} />
                <line className="box-cap" x1={x(row.maximum)} x2={x(row.maximum)} y1={y - 6} y2={y + 6} />
                <rect className="browse-box-fill" x={x(row.q1)} y={y - 7} width={Math.max(2, x(row.q3) - x(row.q1))} height="14" />
                <line className="box-median-line" x1={x(row.median)} x2={x(row.median)} y1={y - 8} y2={y + 8} />
                <title>{`${row.gene_symbol}: min=${niceR(row.minimum)}, Q1=${niceR(row.q1)}, median=${niceR(row.median)}, Q3=${niceR(row.q3)}, max=${niceR(row.maximum)}`}</title>
              </g>
            );
          })}
          <text className="chart-axis-label" x={left + axisWidth / 2} y={height - 2} textAnchor="middle">
            {valueLabel}
          </text>
          <text
            className="chart-axis-label"
            x="18"
            y={(top + bottom) / 2}
            textAnchor="middle"
            transform={`rotate(-90 18 ${(top + bottom) / 2})`}
          >
            Gene
          </text>
        </svg>
      </div>
    </div>
  );
}

function BrowseExpressionTables({ expression, browseState, onSelectGene }) {
  const metric = expression?.metric || 'median_expression';
  const label = browseState.targetModality === 'protein_expression' ? 'Median protein' : 'Median expression';
  const columns = [
    {
      key: 'gene_symbol',
      label: browseState.targetModality === 'protein_expression' ? 'Protein/Gene' : 'Gene',
      render: (row) => <BrowseGeneButton gene={row.gene_symbol} onSelect={onSelectGene} />,
    },
    { key: metric, label, render: (row) => niceR(row[metric]) },
    { key: 'mean_value', label: 'Mean', render: (row) => niceR(row.mean_value) },
    { key: 'valid_sample_count', label: 'n', render: (row) => niceCount(row.valid_sample_count) },
  ];
  return (
    <Section
      title="Expression Extremes"
      eyebrow={`${expression?.dataset || browseState.dataset} · ${browseState.targetModality === 'protein_expression' ? 'Protein' : 'Gene'} expression`}
      scope={`Analysis · ${expression?.dataset || browseState.dataset} · ${expression?.subtype || browseState.subtype}`}
      action={<span className="row-count">{niceCount(expression?.sample_count || 0)} {expression?.sample_kind || 'samples'} · {niceCount(expression?.feature_count || 0)} features</span>}
    >
      <div className="split-tables">
        <div className="subtable-block">
          <span className="subtable-title">Highest median</span>
          <DataTable rows={expression?.highest || []} columns={columns} empty="No expression rows are available." />
        </div>
        <div className="subtable-block">
          <span className="subtable-title">Lowest median</span>
          <DataTable rows={expression?.lowest || []} columns={columns} empty="No expression rows are available." />
        </div>
      </div>
      <div className="browse-boxplot-grid">
        <BrowseBoxplotPanel title="Highest median distribution" rows={expression?.highest || []} valueLabel={label} />
        <BrowseBoxplotPanel title="Lowest median distribution" rows={expression?.lowest || []} valueLabel={label} />
      </div>
    </Section>
  );
}

function BrowseDependencyTables({ dependency, onSelectGene }) {
  const columns = [
    { key: 'gene_symbol', label: 'Gene', render: (row) => <BrowseGeneButton gene={row.gene_symbol} onSelect={onSelectGene} /> },
    { key: 'median_chronos_score', label: 'Median Chronos', render: (row) => niceR(row.median_chronos_score) },
    { key: 'mean_chronos_score', label: 'Mean', render: (row) => niceR(row.mean_chronos_score) },
    { key: 'dependent_cell_line_count', label: 'Dependent', render: (row) => niceCount(row.dependent_cell_line_count) },
    { key: 'dependency_fraction', label: 'Fraction', render: (row) => nicePercent(row.dependency_fraction) },
  ];
  return (
    <Section
      title="Dependency Extremes"
      eyebrow="DepMap Chronos"
      scope={`Analysis · DepMap · ${dependency?.subtype || 'All'} (cell-line subtype context)`}
      action={<span className="row-count">{niceCount(dependency?.cell_line_count || 0)} cell lines · {niceCount(dependency?.gene_count || 0)} genes</span>}
    >
      <div className="split-tables">
        <div className="subtable-block">
          <span className="subtable-title">Strongest dependency (most negative)</span>
          <DataTable rows={dependency?.strongest_dependency || []} columns={columns} empty="No dependency rows are available." />
        </div>
        <div className="subtable-block">
          <span className="subtable-title">Weakest dependency (most positive)</span>
          <DataTable rows={dependency?.weakest_dependency || []} columns={columns} empty="No dependency rows are available." />
        </div>
      </div>
      <div className="browse-boxplot-grid">
        <BrowseBoxplotPanel title="Strongest dependency distribution" rows={dependency?.strongest_dependency || []} valueLabel="Chronos score" />
        <BrowseBoxplotPanel title="Weakest dependency distribution" rows={dependency?.weakest_dependency || []} valueLabel="Chronos score" />
      </div>
    </Section>
  );
}

function BrowsePage({ subtypes, onSelectGene }) {
  const [browseState, setBrowseState] = useState({
    dataset: 'TCGA',
    subtype: 'All',
    targetModality: 'gene_expression',
    limit: 25,
  });
  const [payload, setPayload] = useState(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState('');

  useEffect(() => {
    let cancelled = false;
    const params = new URLSearchParams();
    params.set('dataset', browseState.dataset);
    params.set('subtype', browseState.subtype);
    params.set('target_modality', browseState.targetModality);
    params.set('limit', String(browseState.limit));
    Promise.resolve()
      .then(() => {
        if (cancelled) return null;
        setLoading(true);
        setError('');
        return apiGet(`/api/v1/browse/subtype?${params.toString()}`);
      })
      .then((nextPayload) => {
        if (!cancelled && nextPayload) setPayload(nextPayload);
      })
      .catch((failure) => {
        if (cancelled) return;
        setPayload(null);
        setError(failure.message || 'Browse request failed.');
      })
      .finally(() => {
        if (!cancelled) setLoading(false);
      });
    return () => {
      cancelled = true;
    };
  }, [browseState]);

  function updateBrowseState(patch) {
    setPayload(null);
    setBrowseState((current) => normalizeBrowseState(current, patch));
  }

  function selectGene(gene) {
    onSelectGene(gene, browseSearchContext(browseState));
  }

  const currentPayload = browsePayloadMatches(payload, browseState) ? payload : null;
  const warnings = currentPayload?.warnings || [];
  const selectedSource = BROWSE_SOURCES.find((source) => source.key === browseState.dataset);
  return (
    <section className="workspace browse-page">
      <header className="workspace-header">
        <div>
          <span className="eyebrow">Browse</span>
          <h2>Explore a data source</h2>
        </div>
      </header>

      <div className="analysis-controls browse-controls">
        <div className="analysis-controls__grid">
          <InfoField className="field-group">
            <label htmlFor="browse-dataset">Data source</label>
            {['CCLE', 'DEPMAP'].includes(browseState.dataset) ? <InfoNotice label="Cell-line Browse context">Cell-line subtype labels are heuristic proxies. Opening a gene loads single-target search with this CCLE subtype and TCGA / All patient context.</InfoNotice> : null}
            <select
              id="browse-dataset"
              value={browseState.dataset}
              onChange={(event) => updateBrowseState({ dataset: event.target.value })}
            >
              {BROWSE_SOURCES.map((source) => <option key={source.key} value={source.key}>{source.label}</option>)}
            </select>
          </InfoField>
          <InfoField className="field-group">
            <label htmlFor="browse-modality">Data type</label>
            <select
              id="browse-modality"
              value={browseState.targetModality}
              disabled={selectedSource.modalities.length === 1}
              onChange={(event) => updateBrowseState({ targetModality: event.target.value })}
            >
              {selectedSource.modalities.map((modality) => <option key={modality} value={modality}>{BROWSE_MODALITIES[modality]}</option>)}
            </select>
          </InfoField>
          <InfoField className="field-group">
            <label htmlFor="browse-subtype">Subtype</label>
            <select
              id="browse-subtype"
              value={browseState.subtype}
              onChange={(event) => updateBrowseState({ subtype: event.target.value })}
            >
              {subtypes.map((subtype) => (
                <option key={subtype} value={subtype}>{subtype}</option>
              ))}
            </select>
          </InfoField>
          <InfoField className="field-group">
            <label htmlFor="browse-limit">Rows per list</label>
            <select
              id="browse-limit"
              value={browseState.limit}
              onChange={(event) => updateBrowseState({ limit: Number(event.target.value) })}
            >
              {[10, 25, 50, 100].map((limit) => (
                <option value={limit} key={limit}>{limit}</option>
              ))}
            </select>
          </InfoField>
        </div>
      </div>

      <ScopeLabels scope={[`${selectedSource.label} · ${BROWSE_MODALITIES[browseState.targetModality]}`, `Ranking subtype: ${browseState.subtype}`, 'Composition retains all subtypes in this source']} />
      {loading ? <div className="alert" role="status">Loading subtype browse summaries...</div> : null}
      {error ? <div className="alert alert--error">{error}</div> : null}
      {warnings.length ? (
        <div className="alert alert--warning">
          {warnings.map((warning) => <p key={warning}>{warning}</p>)}
        </div>
      ) : null}
      {currentPayload ? (
        <div className="results-stack">
          <SubtypePieCharts distributions={currentPayload.subtype_distributions || []} selectedSubtype={browseState.subtype} />
          {browseState.targetModality !== 'dependency' && currentPayload.expression ? <BrowseExpressionTables expression={currentPayload.expression} browseState={browseState} onSelectGene={selectGene} /> : null}
          {browseState.targetModality === 'dependency' && currentPayload.dependency ? <BrowseDependencyTables dependency={currentPayload.dependency} onSelectGene={selectGene} /> : null}
        </div>
      ) : null}
    </section>
  );
}

function App() {
  const [activePage, setActivePage] = useState(readInitialPage);
  const [state, setState] = useState(readInitialState);
  const [subtypes, setSubtypes] = useState(DEFAULT_SUBTYPES);
  const [survivalEndpoints, setSurvivalEndpoints] = useState([
    { key: 'OS', label: 'OS', available_datasets: ['TCGA', 'METABRIC'] },
  ]);
  const [survivalEndpointsLoaded, setSurvivalEndpointsLoaded] = useState(false);
  const primaryButtonRef = useRef(null);
  const autoRunSingleRef = useRef(new URLSearchParams(window.location.search).get('run') === '1');
  const [stageFeatures, setStageFeatures] = useState([
    { key: 'overall_stage', label: 'Overall Stage', available_datasets: ['TCGA', 'METABRIC'] },
  ]);
  const [stageValueOptions, setStageValueOptions] = useState([]);
  const [stageValueLoading, setStageValueLoading] = useState(false);
  const [mutationFeatures, setMutationFeatures] = useState([]);
  const [backendReady, setBackendReady] = useState(false);
  const [geneOptions, setGeneOptions] = useState([]);
  const [analyses, setAnalyses] = useState([]);
  const [resultRevision, setResultRevision] = useState(0);
  const [activeGene, setActiveGene] = useState('');
  const [analysisPage, setAnalysisPage] = useState('');
  const [loading, setLoading] = useState(false);
  const [phenotypeLoading, setPhenotypeLoading] = useState(false);
  const [error, setError] = useState('');
  const [notice, setNotice] = useState('');
  const [history, setHistory] = useState(readHistory);
  const [evidenceScopes, setEvidenceScopes] = useState({
    pathways: 'input',
    interactome: 'input',
    tf: 'input',
  });
  const [correlationEvidence, setCorrelationEvidence] = useState({
    key: '',
    items: [],
    loading: false,
    error: '',
  });
  const correlationEvidenceCache = useRef(new Map());
  const activeQuery = queryTextForPage(state, activePage);
  const deferredGeneQuery = useDeferredValue(activeQuery);
  const targets = useMemo(() => splitTargets(activeQuery), [activeQuery]);
  const activeResult = analyses.find((item) => item.gene === activeGene) || analyses[0] || null;
  const correlationCandidates = useMemo(
    () => correlationGeneCandidates(activeResult, state.fdrFilter, state.supportFilter),
    [activeResult, state.fdrFilter, state.supportFilter],
  );
  const needsCorrelationEvidence = activePage === 'search-single'
    && Object.values(evidenceScopes).includes('correlation');
  const correlationRequest = activeResult?.correlation?.request || {};
  const correlationEvidenceKey = useMemo(
    () => JSON.stringify({
      input_gene: activeResult?.gene || '',
      genes: correlationCandidates.map((row) => [row.name, row.r, row.fdr]),
      datasets: correlationRequest.datasets || state.datasets,
      subtype: correlationRequest.subtype || state.subtype,
      ccle_subtype: resolveCcleSubtype(correlationRequest, state),
      target_modality: correlationRequest.target_modality || state.targetModality,
    }),
    [
      activeResult?.gene,
      correlationCandidates,
      correlationRequest.datasets,
      correlationRequest.subtype,
      correlationRequest.ccle_subtype,
      correlationRequest.target_modality,
      correlationRequest.apply_subtype_to_ccle,
      state.datasets,
      state.subtype,
      state.ccleSubtype,
      state.targetModality,
    ],
  );
  const activeCorrelationEvidence = correlationEvidence.key === correlationEvidenceKey
    ? correlationEvidence
    : {
        key: correlationEvidenceKey,
        items: [],
        loading: needsCorrelationEvidence,
        error: '',
      };

  useEffect(() => {
    if (!needsCorrelationEvidence) return undefined;
    if (!correlationCandidates.length) {
      setCorrelationEvidence({
        key: correlationEvidenceKey,
        items: [],
        loading: false,
        error: 'No correlation genes are available under the current result filters.',
      });
      return undefined;
    }

    let cancelled = false;
    const cached = correlationEvidenceCache.current.get(correlationEvidenceKey);
    if (cached?.result) {
      setCorrelationEvidence({ key: correlationEvidenceKey, loading: false, ...cached.result });
      return undefined;
    }

    const requestDatasets = correlationRequest.datasets || state.datasets;
    const requestSubtype = correlationRequest.subtype || state.subtype;
    const requestModality = correlationRequest.target_modality || state.targetModality;
    const ccleSubtype = resolveCcleSubtype(correlationRequest, state);
    const loader = cached?.promise || Promise.all(
      correlationCandidates.map(async (candidate) => {
        try {
          const payload = await apiGet(
            `/api/v1/relationships/gene/${encodeURIComponent(candidate.name)}?dataset=${encodeURIComponent(relationshipDataset(requestDatasets))}&subtype=${encodeURIComponent(requestSubtype)}&ccle_subtype=${encodeURIComponent(ccleSubtype)}&target_modality=${encodeURIComponent(requestModality)}&limit=12&evidence_only=true`,
          );
          return {
            gene: candidate.name,
            correlation: candidate,
            relationships: payload,
            error: '',
          };
        } catch (relationshipFailure) {
          return {
            gene: candidate.name,
            correlation: candidate,
            relationships: null,
            error: relationshipFailure.message || 'Relationship lookup failed.',
          };
        }
      }),
    ).then((items) => {
      const failed = items.filter((item) => item.error);
      return {
        items: items.filter((item) => item.relationships),
        error: failed.length
          ? `${niceCount(failed.length)} of ${niceCount(items.length)} correlation-gene relationship lookups failed.`
          : '',
      };
    });

    if (!cached?.promise) {
      correlationEvidenceCache.current.set(correlationEvidenceKey, { promise: loader });
    }
    setCorrelationEvidence({
      key: correlationEvidenceKey,
      items: [],
      loading: true,
      error: '',
    });
    loader.then((result) => {
      correlationEvidenceCache.current.set(correlationEvidenceKey, { result });
      if (!cancelled) {
        setCorrelationEvidence({
          key: correlationEvidenceKey,
          loading: false,
          ...result,
        });
      }
    });
    return () => {
      cancelled = true;
    };
  }, [
    correlationCandidates,
    correlationEvidenceKey,
    correlationRequest.apply_subtype_to_ccle,
    correlationRequest.ccle_subtype,
    correlationRequest.datasets,
    correlationRequest.subtype,
    correlationRequest.target_modality,
    needsCorrelationEvidence,
    state.ccleSubtype,
    state.datasets,
    state.subtype,
    state.targetModality,
  ]);

  function updateEvidenceScope(panel, value) {
    setEvidenceScopes((current) => ({ ...current, [panel]: value }));
  }

  useEffect(() => {
    let cancelled = false;
    let retryTimer;

    async function loadMetadataWhenReady() {
      try {
        const subtypePayload = await apiGet('/api/v1/metadata/subtypes');
        if (cancelled) return;
        setSubtypes((subtypePayload.canonical_subtypes || DEFAULT_SUBTYPES).map(normalizeSubtype));
        setBackendReady(true);
        apiGet('/api/v1/metadata/survival-endpoints')
          .then((payload) => { setSurvivalEndpoints(payload.items || []); setSurvivalEndpointsLoaded(true); })
          .catch(() => setSurvivalEndpointsLoaded(true));
        apiGet('/api/v1/metadata/stage-features')
          .then((payload) => setStageFeatures(payload.items || []))
          .catch(() => undefined);
        apiGet('/api/v1/metadata/mutation-features')
          .then((payload) => setMutationFeatures(payload.items || []))
          .catch(() => undefined);
      } catch {
        if (cancelled) return;
        setBackendReady(false);
        retryTimer = window.setTimeout(loadMetadataWhenReady, BACKEND_READY_POLL_MS);
      }
    }

    loadMetadataWhenReady();
    return () => {
      cancelled = true;
      if (retryTimer) window.clearTimeout(retryTimer);
    };
  }, []);

  const availableSurvivalEndpoints = survivalEndpoints.filter(
    (item) => !item.available_datasets || item.available_datasets.some((datasetName) => state.datasets.includes(datasetName)),
  );
  const availableStageFeatures = stageFeatures.filter(
    (item) => !item.available_datasets || item.available_datasets.some((datasetName) => state.datasets.includes(datasetName)),
  );

  useEffect(() => {
    if (survivalEndpointsLoaded && availableSurvivalEndpoints.length && !availableSurvivalEndpoints.some((item) => item.key === state.survivalEndpoint)) {
      setState((current) => ({ ...current, survivalEndpoint: availableSurvivalEndpoints[0].key }));
    }
  }, [availableSurvivalEndpoints, state.survivalEndpoint, survivalEndpointsLoaded]);

  useEffect(() => {
    if (autoRunSingleRef.current && activePage === 'search-single' && backendReady && survivalEndpointsLoaded && !loading && primaryButtonRef.current && !primaryButtonRef.current.disabled) {
      autoRunSingleRef.current = false;
      primaryButtonRef.current.click();
    }
  }, [activePage, backendReady, survivalEndpointsLoaded, loading]);

  useEffect(() => {
    if (availableStageFeatures.length && !availableStageFeatures.some((item) => item.key === state.stageFeature)) {
      setState((current) => ({ ...current, stageFeature: availableStageFeatures[0].key }));
    }
  }, [availableStageFeatures, state.stageFeature]);

  useEffect(() => {
    if (!mutationFeatures.length) return;
    const supportedFields = new Set(mutationFeatures.map((feature) => feature.field));
    setState((current) => {
      const nextFilters = Object.fromEntries(
        Object.entries(current.mutationFilters || {}).filter(([field]) => supportedFields.has(field)),
      );
      if (Object.keys(nextFilters).length === Object.keys(current.mutationFilters || {}).length) {
        return current;
      }
      return { ...current, mutationFilters: nextFilters };
    });
  }, [mutationFeatures]);

  useEffect(() => {
    if (!backendReady) {
      setStageValueOptions([]);
      setStageValueLoading(false);
      return;
    }
    const params = new URLSearchParams();
    params.set('stage_feature', state.stageFeature);
    params.set('datasets', state.datasets.join(','));
    params.set('subtype', state.phenotypeSubtype);
    params.set('target_modality', state.targetModality);
    if (Object.keys(state.mutationFilters || {}).length) {
      params.set('mutation_filters', JSON.stringify(state.mutationFilters));
    }
    setStageValueLoading(true);
    apiGet(`/api/v1/metadata/stage-values?${params.toString()}`)
      .then((payload) => setStageValueOptions(payload.items || []))
      .catch(() => setStageValueOptions([]))
      .finally(() => setStageValueLoading(false));
  }, [backendReady, state.datasets, state.phenotypeSubtype, state.targetModality, state.stageFeature, state.mutationFilters]);

  useEffect(() => {
    const available = new Set(stageValueOptions.map((item) => item.value));
    setState((current) => {
      const selected = current.stageFilters?.[current.stageFeature] || [];
      if (!selected.length) return current;
      const nextSelected = selected.filter((value) => available.has(value));
      if (nextSelected.length === selected.length) return current;
      const nextFilters = { ...(current.stageFilters || {}) };
      if (nextSelected.length) nextFilters[current.stageFeature] = nextSelected;
      else delete nextFilters[current.stageFeature];
      return { ...current, stageFilters: nextFilters };
    });
  }, [stageValueOptions, state.stageFeature]);

  useEffect(() => {
    if (typeof window === 'undefined') return;
    const params = isSearchPage(activePage)
      ? buildShareSearch(state, activePage)
      : new URLSearchParams({ tab: activePage }).toString();
    const nextUrl = `${window.location.pathname}?${params}`;
    window.history.replaceState(null, '', nextUrl);
  }, [activePage, state]);

  useEffect(() => {
    const deferredTargets = splitTargets(deferredGeneQuery);
    const query = (activePage === 'search-multi'
      ? deferredTargets.at(-1)
      : deferredTargets[0]) || deferredGeneQuery.trim();
    if (!query) {
      setGeneOptions([]);
      return;
    }
    apiGet(`/api/v1/metadata/genes?q=${encodeURIComponent(query)}&limit=12&target_modality=${encodeURIComponent(state.targetModality)}`)
      .then((payload) => {
        startTransition(() => setGeneOptions(payload.items || []));
      })
      .catch(() => undefined);
  }, [activePage, deferredGeneQuery, state.targetModality]);

  useEffect(() => {
    if (!analyses.length) {
      setActiveGene('');
      return;
    }
    if (!analyses.some((item) => item.gene === activeGene)) {
      setActiveGene(analyses[0].gene);
    }
  }, [activeGene, analyses]);

  function analysisRequest(targetItems, targetType = 'gene', includeFullResults = false) {
    return {
      target_type: targetType,
      target_items: targetItems,
      target_modality: state.targetModality,
      datasets: state.datasets,
      subtype: state.subtype,
      mutation_filters: state.mutationFilters,
      stage_filters: state.stageFilters,
      correlation_method: state.method,
      ccle_subtype: state.ccleSubtype,
      apply_subtype_to_ccle: state.ccleSubtype !== 'All',
      include_full_results: includeFullResults,
      r_threshold: 0.3,
      stage_feature: state.stageFeature,
      include_stage_heatmap: true,
      top_n: 10,
    };
  }

  function geneSetRequest(targetItems) {
    return {
      target_items: targetItems,
      target_modality: state.targetModality,
      datasets: state.datasets,
      subtype: state.subtype,
      mutation_filters: state.mutationFilters,
      stage_filters: state.stageFilters,
      ccle_subtype: state.ccleSubtype,
      max_clusters: 6,
      similar_limit: 12,
      pathway_limit: 20,
      drug_limit: 20,
      min_shared_sensitive_genes: 2,
      min_target_genes: 2,
      survival_endpoint: state.survivalEndpoint,
    };
  }

  function evidenceAnnotationRequest(genes, drugs) {
    return {
      genes: [...new Set(genes.filter(Boolean).map((gene) => String(gene).trim().toUpperCase()))].slice(0, 200),
      drugs: [...new Set(drugs.filter(Boolean).map((drug) => String(drug).trim()))].slice(0, 500),
      datasets: state.datasets,
      subtype: state.phenotypeSubtype,
      mutation_filters: state.mutationFilters,
      stage_filters: state.stageFilters,
      target_modality: state.targetModality,
      survival_endpoint: state.survivalEndpoint,
      prognostic_fdr_threshold: 0.10,
    };
  }

  function remember(page) {
    const entry = {
      id: `${Date.now()}`,
      saved_at: new Date().toISOString(),
      snapshot: state,
      page,
      summary: formatQuery(state, page),
    };
    setHistory((current) => {
      const next = [
        entry,
        ...current.filter(
          (item) => item.page !== page || JSON.stringify(item.snapshot) !== JSON.stringify(state),
        ),
      ].slice(0, MAX_HISTORY);
      writeHistory(next);
      return next;
    });
  }

  async function runTargetAnalysis(targetItems, targetType) {
    const resultLabel = targetType === 'signature'
      ? `Signature: ${targetItems.join(' + ')}`
      : targetItems[0];
    try {
      const [correlation, expressionOverviewResult, relationshipItems, survivalResult, stageResult] = await Promise.all([
        apiPost('/api/v1/analyze/correlation', analysisRequest(targetItems, targetType)),
        apiPost('/api/v1/analyze/target-expression-overview', {
          datasets: state.datasets,
          target_type: targetType,
          target_items: targetItems,
          target_modality: state.targetModality,
        })
          .then((payload) => ({ payload }))
          .catch((overviewFailure) => ({ error: overviewFailure.message || 'Target-expression overview failed.' })),
        Promise.all(
          targetItems.map((gene) =>
            apiGet(
              `/api/v1/relationships/gene/${encodeURIComponent(gene)}?dataset=${encodeURIComponent(relationshipDataset(state.datasets))}&subtype=${encodeURIComponent(state.subtype)}&ccle_subtype=${encodeURIComponent(state.ccleSubtype)}&target_modality=${encodeURIComponent(state.targetModality)}&limit=20`,
            )
              .then((payload) => ({
                gene,
                correlation: null,
                relationships: payload,
                error: '',
              }))
              .catch((relationshipFailure) => ({
                gene,
                correlation: null,
                relationships: null,
                error: relationshipFailure.message || 'Relationship lookup failed.',
              })),
          ),
        ),
        apiPost('/api/v1/analyze/survival', {
          ...analysisRequest(targetItems, targetType),
          subtype: state.phenotypeSubtype,
          survival_endpoint: state.survivalEndpoint,
        })
          .then((payload) => ({ payload }))
          .catch((survivalFailure) => ({ error: survivalFailure.message || 'Survival analysis failed.' })),
        apiPost('/api/v1/analyze/stage', {
          ...analysisRequest(targetItems, targetType),
          subtype: state.phenotypeSubtype,
          stage_feature: state.stageFeature,
        })
          .then((payload) => ({ payload }))
          .catch((stageFailure) => ({ error: stageFailure.message || 'Stage analysis failed.' })),
      ]);
      const topGenes = [
        ...(correlation.result?.gene_gene?.top_positive || []).slice(0, 8).map((row) => row.name),
        ...(correlation.result?.gene_gene?.top_negative || []).slice(0, 8).map((row) => row.name),
      ];
      const topPathways = [
        ...(correlation.result?.gene_pathway?.top_positive || []).slice(0, 6).map((row) => row.name),
        ...(correlation.result?.gene_pathway?.top_negative || []).slice(0, 6).map((row) => row.name),
      ];
      let druggability = null;
      let annotationError = '';
      try {
        druggability = await apiPost('/api/v1/analyze/druggability', {
          genes: [...new Set([...targetItems, ...topGenes])],
          pathways: topPathways,
        });
      } catch (annotationFailure) {
        annotationError = annotationFailure.message || 'Annotation lookup failed.';
      }
      const displayedGenes = [
        ...(correlation.result?.gene_gene?.top_positive || []).map((row) => row.name),
        ...(correlation.result?.gene_gene?.top_negative || []).map((row) => row.name),
      ];
      const displayedDrugs = [
        ...(correlation.result?.gene_drug?.top_positive || []).map((row) => row.name),
        ...(correlation.result?.gene_drug?.top_negative || []).map((row) => row.name),
      ];
      let evidenceAnnotations = null;
      let evidenceAnnotationError = '';
      try {
        evidenceAnnotations = await apiPost(
          '/api/v1/analyze/evidence-annotations',
          evidenceAnnotationRequest([...targetItems, ...displayedGenes], displayedDrugs),
        );
      } catch (evidenceFailure) {
        evidenceAnnotationError = evidenceFailure.message || 'Clinical-context annotation failed.';
        annotationError = [annotationError, evidenceFailure.message || 'Clinical-context annotation failed.']
          .filter(Boolean)
          .join(' ');
      }
      const successfulRelationshipItems = relationshipItems.filter((item) => item.relationships);
      const relationshipFailures = relationshipItems.filter((item) => item.error);
      return {
        gene: resultLabel,
        targetItems,
        targetType,
        correlation,
        targetExpressionOverview: expressionOverviewResult.payload || null,
        targetExpressionOverviewError: expressionOverviewResult.error || '',
        relationships: targetType === 'gene' ? successfulRelationshipItems[0]?.relationships || null : null,
        inputEvidenceItems: successfulRelationshipItems,
        relationshipError: relationshipFailures.length
          ? `${niceCount(relationshipFailures.length)} of ${niceCount(targetItems.length)} input-gene relationship lookups failed.`
          : '',
        relationshipWarnings: [...new Set(successfulRelationshipItems.flatMap(
          (item) => item.relationships?.warnings || [],
        ))],
        survival: survivalResult.payload || null,
        survivalError: survivalResult.error || '',
        stage: stageResult.payload || null,
        stageError: stageResult.error || '',
        druggability,
        evidenceAnnotations,
        evidenceAnnotationError,
        completedAt: new Date().toISOString(),
        annotationError,
      };
    } catch (analysisFailure) {
      return { gene: resultLabel, targetItems, targetType, error: analysisFailure.message || 'Analysis failed.' };
    }
  }

  async function runGeneSetAnalysis(targetItems) {
    const resultLabel = `Set: ${targetItems.join(' + ')}`;
    try {
      const geneSet = await apiPost('/api/v1/analyze/gene-set', geneSetRequest(targetItems));
      const resolved = geneSet.target_resolution?.resolved_items || targetItems;
      const similarFeatureSearch = geneSet.similarity?.similar_features || {};
      const similarGenes = [
        ...(similarFeatureSearch.shared_results || []).map((row) => row.name),
        ...(similarFeatureSearch.by_target || []).flatMap((item) =>
          (item.results || []).map((row) => row.name)
        ),
      ];
      const drugs = [
        ...(geneSet.shared_drug_sensitivity?.results || []).map((row) => row.drug_name),
        ...(geneSet.multi_target_drugs?.results || []).map((row) => row.drug_name),
      ];
      let evidenceAnnotations = null;
      let annotationError = '';
      try {
        evidenceAnnotations = await apiPost(
          '/api/v1/analyze/evidence-annotations',
          { ...evidenceAnnotationRequest([...resolved, ...similarGenes], drugs), subtype: state.subtype },
        );
      } catch (evidenceFailure) {
        annotationError = evidenceFailure.message || 'Clinical-context annotation failed.';
      }
      return {
        gene: resultLabel,
        targetItems,
        targetType: 'gene_set',
        geneSet,
        evidenceAnnotations,
        evidenceAnnotationError: annotationError,
        completedAt: new Date().toISOString(),
        annotationError,
      };
    } catch (analysisFailure) {
      return {
        gene: resultLabel,
        targetItems,
        targetType: 'gene_set',
        error: analysisFailure.message || 'Molecular-set analysis failed.',
      };
    }
  }

  async function runAnalysis() {
    const isMultiGene = activePage === 'search-multi';
    if ((!isMultiGene && targets.length !== 1) || (isMultiGene && targets.length < 2)) {
      setError(
        isMultiGene
          ? 'Enter at least two distinct targets for target-set analysis.'
          : 'Enter exactly one target for a single-target report.',
      );
      return;
    }
    if (isMultiGene && targets.length > 200) {
      setError('Target-set analysis accepts at most 200 distinct targets per query.');
      return;
    }
    setLoading(true);
    setError('');
    setNotice('');
    try {
      const result = isMultiGene
        ? await runGeneSetAnalysis(targets)
        : await runTargetAnalysis(targets, 'gene');
      const results = [result];
      setAnalyses(results);
      setResultRevision((revision) => revision + 1);
      setActiveGene(results[0]?.gene || '');
      setAnalysisPage(activePage);
      remember(activePage);
      const failures = results.filter((item) => item.error);
      if (failures.length === results.length) setError(failures[0].error);
      else if (failures.length) setNotice(`${failures.length} query failed.`);
    } finally {
      setLoading(false);
    }
  }

  async function refreshPhenotype() {
    if (!activeResult?.gene || activeResult.error) return;
    const gene = activeResult.gene;
    const request = activeResult.correlation?.request || {};
    const targetItems = request.target_items || activeResult.targetItems || [gene];
    const targetType = request.target_type || activeResult.targetType || 'gene';
    setPhenotypeLoading(true);
    setNotice('');
    try {
      const annotationGenes = activeResult.evidenceAnnotations?.request?.genes || targetItems;
      const annotationDrugs = activeResult.evidenceAnnotations?.request?.drugs || [];
      const [survivalResult, stageResult, annotationResult] = await Promise.all([
        apiPost('/api/v1/analyze/survival', {
          ...analysisRequest(targetItems, targetType),
          subtype: state.phenotypeSubtype,
          survival_endpoint: state.survivalEndpoint,
        })
          .then((payload) => ({ payload }))
          .catch((survivalFailure) => ({ error: survivalFailure.message || 'Survival analysis failed.' })),
        apiPost('/api/v1/analyze/stage', {
          ...analysisRequest(targetItems, targetType),
          subtype: state.phenotypeSubtype,
          stage_feature: state.stageFeature,
        })
          .then((payload) => ({ payload }))
          .catch((stageFailure) => ({ error: stageFailure.message || 'Stage analysis failed.' })),
        apiPost(
          '/api/v1/analyze/evidence-annotations',
          evidenceAnnotationRequest(annotationGenes, annotationDrugs),
        )
          .then((payload) => ({ payload }))
          .catch((annotationFailure) => ({ error: annotationFailure.message || 'Clinical-context annotation failed.' })),
      ]);
      setAnalyses((current) =>
        current.map((item) =>
          item.gene === gene
            ? {
                ...item,
                survival: survivalResult.payload || null,
                survivalError: survivalResult.error || '',
                stage: stageResult.payload || null,
                stageError: stageResult.error || '',
                evidenceAnnotations: annotationResult.payload || item.evidenceAnnotations,
                evidenceAnnotationError: annotationResult.error || '',
                annotationError: annotationResult.error || '',
              }
            : item,
        ),
      );
      if (survivalResult.error || stageResult.error || annotationResult.error) setNotice('Updated phenotype panels with warnings.');
      else setNotice('Updated phenotype panels.');
    } finally {
      setPhenotypeLoading(false);
    }
  }

  async function exportActiveResult() {
    if (!activeResult?.gene || activeResult.error) return;
    setNotice('');
    if (activeResult.targetType === 'gene_set' && activeResult.geneSet) {
      const payload = activeResult.geneSet;
      const targetItems = payload.target_resolution?.resolved_items || activeResult.targetItems || [];
      const stem = slugify(`molecular_set_${targetItems.join('_')}_${payload.request.datasets.join('_')}_${payload.request.subtype}`);
      downloadText(
        `${stem}_result.json`,
        JSON.stringify({
          gene_set: payload,
          evidence_annotations: activeResult.evidenceAnnotations,
          result_summary: buildResultSummary(activeResult),
        }, null, 2),
        'application/json;charset=utf-8;',
      );
      const similarFeatureSearch = payload.similarity?.similar_features || {};
      const sharedSimilarRows = similarFeatureSearch.shared_results || [];
      const byTargetSimilarRows = (similarFeatureSearch.by_target || []).flatMap((item) =>
        (item.results || []).map((row) => ({ similarity_view: item.target, ...row }))
      );
      const sharedTFRows = (direction) => (payload.shared_tf_evidence?.[direction]?.results || []).map((row) => ({
        ...row,
        evidence: JSON.stringify(row.evidence || []),
        evidence_source: 'ChIP-Atlas',
        query_scope: payload.shared_tf_evidence.query_scope,
        total_shared_matches: payload.shared_tf_evidence[direction].total_count,
      }));
      const pathwayRows = (payload.pathway_enrichment?.analyses || []).flatMap((analysis) =>
        (analysis.results || []).map((row) => ({
          scope: analysis.scope,
          cluster_id: analysis.cluster_id,
          ...row,
        }))
      );
      [
        ['similar_features_shared', sharedSimilarRows],
        ['shared_rbp_input_rna_edges', payload.shared_rbp_evidence?.pairwise_edges || []],
        ['shared_rna_binding_proteins', (payload.shared_rbp_evidence?.results || []).map((row) => ({
          ...row, evidence: JSON.stringify(row.evidence),
          total_shared_matches: payload.shared_rbp_evidence.total_count,
          query_scope: payload.shared_rbp_evidence.query_scope,
        }))],
        ['shared_rbp_pairs', (payload.shared_rbp_evidence?.results || []).flatMap((row) => row.evidence.map((pair) => ({
          ...pair, summaries: pair.summaries.join(' · '),
        })))],
        ['query_target_survival', (payload.survival?.results || []).map((row) => ({ ...row, request: JSON.stringify(row.request), single_target_url: new URL(singleTargetSurvivalHref(row), window.location.href).href }))],
        ['similar_features_by_target', byTargetSimilarRows],
        ['shared_upstream_tfs', sharedTFRows('upstream')],
        ['shared_downstream_target_genes', sharedTFRows('downstream')],
        ['shared_tf_binding_pairs', ['upstream', 'downstream'].flatMap((direction) =>
          (payload.shared_tf_evidence?.[direction]?.results || []).flatMap((row) =>
            (row.evidence || []).map((pair) => ({ direction, shared_gene: row.gene, evidence_source: 'ChIP-Atlas', ...pair }))
          )
        )],
        ['pathway_enrichment', pathwayRows],
        ['shared_drug_sensitivity', payload.shared_drug_sensitivity?.results || []],
        ['multi_target_drugs', payload.multi_target_drugs?.results || []],
      ].forEach(([label, rows]) => {
        if (rows.length) downloadText(`${stem}_${label}.csv`, encodeCsv(rows), 'text/csv;charset=utf-8;');
      });
      setNotice('Exported molecular-set analysis.');
      return;
    }
    const request = activeResult.correlation?.request || {};
    const targetItems = request.target_items || activeResult.targetItems || [activeResult.gene];
    const targetType = request.target_type || activeResult.targetType || 'gene';
    const payload = await apiPost(
      '/api/v1/analyze/correlation',
      { ...request, include_full_results: true },
    );
    const bundle = {
      result_summary: buildResultSummary(activeResult, state),
      correlation: payload,
      target_expression_overview: activeResult.targetExpressionOverview,
      target_expression_overview_error: activeResult.targetExpressionOverviewError,
      relationships: activeResult.relationships,
      input_gene_relationships: activeResult.inputEvidenceItems || [],
      relationship_error: activeResult.relationshipError,
      druggability: activeResult.druggability,
      evidence_annotations: activeResult.evidenceAnnotations,
      annotation_error: activeResult.annotationError,
      survival: activeResult.survival,
      survival_error: activeResult.survivalError,
      stage: activeResult.stage,
      stage_error: activeResult.stageError,
    };
    const targetStem = targetType === 'signature' ? `signature_${targetItems.join('_')}` : targetItems[0];
    const stem = slugify(`${targetStem}_${(request.datasets || []).join('_')}_${request.subtype}`);
    downloadText(`${stem}_result.json`, JSON.stringify(bundle, null, 2), 'application/json;charset=utf-8;');
    ['gene_gene', 'ccle_gene_gene', 'gene_pathway', 'gene_drug'].forEach((blockName) => {
      const rows = payload.result?.[blockName]?.full_results || [];
      if (rows.length) downloadText(`${stem}_${blockName}.csv`, encodeCsv(rows), 'text/csv;charset=utf-8;');
    });
    setNotice(`Exported ${targetType === 'signature' ? 'multi-gene signature' : targetItems[0]}.`);
  }

  async function copyLink() {
    try {
      const url = `${window.location.origin}${window.location.pathname}?${buildShareSearch(state, activePage)}`;
      await navigator.clipboard.writeText(url);
      setNotice('Copied query link.');
    } catch {
      setNotice('Unable to copy link automatically.');
    }
  }

  function loadHistory(snapshot, page) {
    const legacyMultiGeneQuery = !snapshot.multiGeneQuery && splitTargets(snapshot.geneQuery || '').length > 1
      ? snapshot.geneQuery
      : '';
    const restoredPage = isSearchPage(page)
      ? page
      : splitTargets(legacyMultiGeneQuery || snapshot.multiGeneQuery || snapshot.geneQuery || '').length > 1
        ? 'search-multi'
        : 'search-single';
    setState({
      ...DEFAULT_STATE,
      ...snapshot,
      ...(legacyMultiGeneQuery ? { multiGeneQuery: legacyMultiGeneQuery } : {}),
      subtype: normalizeSubtype(snapshot.subtype),
      phenotypeSubtype: normalizeSubtype(snapshot.phenotypeSubtype || snapshot.subtype),
      ccleSubtype: normalizeSubtype(
        snapshot.ccleSubtype
        || (snapshot.applySubtypeToCcle === false ? 'All' : snapshot.subtype),
      ),
      evidence: { ...DEFAULT_STATE.evidence, ...(snapshot.evidence || {}) },
    });
    setAnalyses([]);
    setActiveGene('');
    setAnalysisPage('');
    setActivePage(restoredPage);
    setNotice('Loaded recent query.');
  }

  function resetWorkspace() {
    setState(DEFAULT_STATE);
    setAnalyses([]);
    setActiveGene('');
    setAnalysisPage('');
    setPhenotypeLoading(false);
    setError('');
    setNotice('');
    setGeneOptions([]);
  }

  function openSearchGene(gene, context = {}) {
    const targetModality = context.targetModality || 'gene_expression';
    const dataset = context.dataset || state.datasets[0] || 'TCGA';
    const subtype = normalizeSubtype(context.subtype || state.subtype);
    setState((current) => ({
      ...current,
      geneQuery: gene,
      subtype,
      phenotypeSubtype: subtype,
      ccleSubtype: context.ccleSubtype || subtype,
      targetModality,
      datasets: normalizeDatasetsForModality([dataset], targetModality),
    }));
    setAnalyses([]);
    setActiveGene('');
    setAnalysisPage('');
    setError('');
    setNotice(`Loaded ${gene} from Browse.`);
    setActivePage('search-single');
  }

  function openPage(page) {
    if (isSearchPage(page) && analysisPage && analysisPage !== page) {
      setAnalyses([]);
      setActiveGene('');
      setAnalysisPage('');
      setError('');
      setNotice('');
    }
    setActivePage(page);
  }

  function navigateSummaryEvidence(section) {
    const isSet = activeResult?.targetType === 'gene_set';
    if (!isSet) {
      const evidenceKey = { correlations: 'genes', pathways: 'pathways', sensitivity: 'drugs' }[section];
      if (evidenceKey) setState((current) => ({
        ...current, evidence: { ...current.evidence, [evidenceKey]: true },
      }));
      if (section === 'pathways') updateEvidenceScope('pathways', 'input');
    }
    const target = isSet && section === 'prognosis' && activeResult?.geneSet?.survival ? 'query-survival'
      : !isSet && section === 'drug-targets' ? 'prognosis' : section;
    // Allow conditional evidence panels to mount before scrolling and moving keyboard focus.
    window.requestAnimationFrame(() => window.requestAnimationFrame(() => {
      const element = document.getElementById(`evidence-${target}`)
        || (target.startsWith('shared-tf-') && (document.getElementById('evidence-shared-tf') || document.getElementById('evidence-similarity')));
      if (!element) return;
      revealEvidence(element);
      window.requestAnimationFrame(() => {
        element.scrollIntoView({ block: 'start', behavior: 'auto' });
        element.focus({ preventScroll: true });
      });
    }));
  }

  return (
    <main className="app-shell">
      <nav className="top-tabs" aria-label="Primary workspace tabs">
        {APP_TABS.map((tab) => (
          <button
            key={tab.key}
            type="button"
            className={activePage === tab.key ? 'active' : ''}
            onClick={() => openPage(tab.key)}
          >
            {tab.label}
          </button>
        ))}
      </nav>

      {activePage === 'guide' ? <GuidePage setActivePage={openPage} /> : null}
      {activePage === 'browse' ? <BrowsePage subtypes={subtypes} onSelectGene={openSearchGene} /> : null}
      {isSearchPage(activePage) ? (
        <div className="explorer-shell">
          <QueryPanel
            state={state}
            setState={setState}
            subtypes={subtypes}
            geneOptions={geneOptions}
            mutationFeatures={mutationFeatures}
            backendReady={backendReady}
            loading={loading}
            runAnalysis={runAnalysis}
            recentQueries={history}
            loadHistory={loadHistory}
            queryMode={activePage === 'search-multi' ? 'multi' : 'single'}
            survivalEndpoints={survivalEndpoints}
            primaryButtonRef={primaryButtonRef}
          />

          <section className="workspace">
            <header className="workspace-header">
              <div>
                <span className="eyebrow">
                  {activePage === 'search-multi' ? 'Multiple-target analysis' : 'Single-target query'}
                </span>
                <h2>{formatQuery(state, activePage)}</h2>
              </div>
              <div className="header-actions">
                <button type="button" className="secondary-button" onClick={copyLink}>
                  Share
                </button>
                <button type="button" className="secondary-button" onClick={exportActiveResult} disabled={!activeResult || activeResult.error}>
                  Export
                </button>
              </div>
            </header>

            {error ? <div className="alert alert--error">{error}</div> : null}
            {notice ? <div className="alert">{notice}</div> : null}

            {activePage === 'search-single' ? (
              <GeneTabs analyses={analyses} activeGene={activeGene} setActiveGene={setActiveGene} />
            ) : null}

            <CollapsibleResultsContext.Provider key={`${activePage}-${resultRevision}`} value={true}>
            {activeResult?.error ? (
              <div className="empty-state">
                <span className="eyebrow">{activeResult.gene}</span>
                <h2>{activeResult.error}</h2>
              </div>
            ) : activeResult && activePage === 'search-multi' ? (
              <GeneSetWorkspace result={activeResult} onSummaryNavigate={navigateSummaryEvidence} loading={loading} />
            ) : activeResult ? (
              <div className="results-stack">
                <ResultSummary result={activeResult} filters={state} onNavigate={navigateSummaryEvidence} loading={loading || phenotypeLoading} />
                <CohortSummary result={activeResult} />
                <ResultDisclosureTools />
                <InputTargetEvidence
                  result={activeResult}
                  targets={activeResult.correlation?.request?.target_items || activeResult.targetItems || []}
                />
                <TargetExpressionOverview
                  result={activeResult}
                  overview={activeResult.targetExpressionOverview}
                  error={activeResult.targetExpressionOverviewError}
                />
                <MultiGeneTargetSummary result={activeResult} />
                <PhenotypeWorkspace
                  result={activeResult}
                  state={state}
                  setState={setState}
                  subtypes={subtypes}
                  survivalEndpoints={survivalEndpoints}
                  stageFeatures={stageFeatures}
                  stageValueOptions={stageValueOptions}
                  stageValueLoading={stageValueLoading}
                  phenotypeLoading={phenotypeLoading}
                  refreshPhenotype={refreshPhenotype}
                />
                {state.evidence.genes || state.evidence.pathways ? (
                  <CorrelationWorkspace
                    result={activeResult}
                    state={state}
                    setState={setState}
                    subtypes={subtypes}
                    loading={loading}
                    runAnalysis={runAnalysis}
                    pathwayScope={evidenceScopes.pathways}
                    onPathwayScopeChange={(value) => updateEvidenceScope('pathways', value)}
                    correlationEvidence={activeCorrelationEvidence}
                    correlationGeneCount={correlationCandidates.length}
                  />
                ) : null}
                <InteractionWorkspace
                  result={activeResult}
                  state={state}
                  interactomeScope={evidenceScopes.interactome}
                  onInteractomeScopeChange={(value) => updateEvidenceScope('interactome', value)}
                  tfScope={evidenceScopes.tf}
                  onTfScopeChange={(value) => updateEvidenceScope('tf', value)}
                  correlationEvidence={activeCorrelationEvidence}
                  correlationGeneCount={correlationCandidates.length}
                />
                <TherapeuticWorkspace result={activeResult} state={state} />
              </div>
            ) : (
              <EmptyState queryMode={activePage === 'search-multi' ? 'multi' : 'single'} />
            )}
            </CollapsibleResultsContext.Provider>
          </section>

          <button type="button" className="floating-reset-button" onClick={resetWorkspace}>
            Reset
          </button>
        </div>
      ) : null}
    </main>
  );
}

export default App;
