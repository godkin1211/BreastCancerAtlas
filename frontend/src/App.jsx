/* eslint-disable react-hooks/exhaustive-deps */
// LEGACY DASHBOARD: this file is intentionally not mounted by src/main.jsx.
// It is retained in place as an archived product reference while signature and
// pooled-cohort UI semantics are decided in docs/tasks.md. Current work belongs
// in ExplorerApp.jsx unless this dashboard is explicitly restored as an entrypoint.
import { startTransition, useDeferredValue, useEffect, useState } from 'react';
import './App.css';

const API_BASE = import.meta.env.VITE_API_BASE_URL || 'http://127.0.0.1:8000';
const QUERY_HISTORY_KEY = 'breast-cancer-platform:recent-queries';
const MAX_QUERY_HISTORY = 8;
const DEFAULT_QUERY_STATE = {
  geneQuery: 'ERBB2',
  datasets: ['TCGA', 'METABRIC'],
  subtype: 'All',
  correlationMethod: 'pearson',
  applySubtypeToCcle: true,
  survivalEndpoint: 'OS',
  stageFeature: 'overall_stage',
  mutationFilters: {},
  showExperimentalPanels: false,
};

const defaultManifest = {
  platform_name: 'Breast Cancer Atlas',
  runtime_profile: {
    deployment: 'vm-resident-service',
    query_model: 'preloaded matrices plus in-memory cache',
  },
};

function buildUrl(path) {
  return `${API_BASE}${path}`;
}

function readInitialQueryState() {
  if (typeof window === 'undefined') return DEFAULT_QUERY_STATE;
  const params = new URLSearchParams(window.location.search);
  const datasets = (params.get('datasets') || '')
    .split(',')
    .map((item) => item.trim())
    .filter((item) => ['TCGA', 'METABRIC'].includes(item));
  let mutationFilters = {};
  try {
    const rawMutation = params.get('mutation_filters');
    mutationFilters = rawMutation ? JSON.parse(rawMutation) : {};
  } catch {
    mutationFilters = {};
  }
  return {
    geneQuery: params.get('target') || DEFAULT_QUERY_STATE.geneQuery,
    datasets: datasets.length ? datasets : DEFAULT_QUERY_STATE.datasets,
    subtype: params.get('subtype') || DEFAULT_QUERY_STATE.subtype,
    correlationMethod: params.get('method') || DEFAULT_QUERY_STATE.correlationMethod,
    applySubtypeToCcle: params.get('apply_ccle_subtype') !== 'false',
    survivalEndpoint: params.get('survival_endpoint') || DEFAULT_QUERY_STATE.survivalEndpoint,
    stageFeature: params.get('stage_feature') || DEFAULT_QUERY_STATE.stageFeature,
    mutationFilters: mutationFilters && typeof mutationFilters === 'object' ? mutationFilters : {},
    showExperimentalPanels: params.get('experimental') === 'true',
  };
}

function readRecentQueries() {
  if (typeof window === 'undefined') return [];
  try {
    const payload = window.localStorage.getItem(QUERY_HISTORY_KEY);
    const parsed = payload ? JSON.parse(payload) : [];
    return Array.isArray(parsed) ? parsed : [];
  } catch {
    return [];
  }
}

function persistRecentQueries(entries) {
  if (typeof window === 'undefined') return;
  window.localStorage.setItem(QUERY_HISTORY_KEY, JSON.stringify(entries));
}

async function apiGet(path) {
  const response = await fetch(buildUrl(path));
  if (!response.ok) {
    const detail = await response.text();
    throw new Error(detail || `GET ${path} failed`);
  }
  return response.json();
}

async function apiPost(path, payload) {
  const response = await fetch(buildUrl(path), {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(payload),
  });
  if (!response.ok) {
    let message = `${path} failed`;
    try {
      const detail = await response.json();
      message = detail.detail || message;
    } catch {
      // ignore non-json errors
    }
    throw new Error(message);
  }
  return response.json();
}

function splitTargets(query) {
  return query
    .split(/[\n,;]+/)
    .map((item) => item.trim().toUpperCase())
    .filter(Boolean);
}

function encodeCsv(rows) {
  if (!rows.length) return '';
  const headers = Object.keys(rows[0]);
  const lines = rows.map((row) =>
    headers
      .map((header) => {
        const value = row[header];
        if (Array.isArray(value)) {
          return `"${value.join(' | ')}"`;
        }
        if (value === null || value === undefined) {
          return '';
        }
        const text = String(value).replaceAll('"', '""');
        return /[",\n]/.test(text) ? `"${text}"` : text;
      })
      .join(','),
  );
  return [headers.join(','), ...lines].join('\n');
}

function triggerTextDownload(filename, text, mimeType = 'text/plain;charset=utf-8;') {
  const blob = new Blob([`\uFEFF${text}`], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const link = document.createElement('a');
  link.href = url;
  link.download = filename;
  link.click();
  URL.revokeObjectURL(url);
}

function triggerDownload(filename, csvText) {
  triggerTextDownload(filename, csvText, 'text/csv;charset=utf-8;');
}

function triggerJsonDownload(filename, payload) {
  triggerTextDownload(filename, JSON.stringify(payload, null, 2), 'application/json;charset=utf-8;');
}

function slugifyName(value) {
  return String(value || 'query')
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '_')
    .replace(/^_+|_+$/g, '')
    .slice(0, 60);
}

function buildShareableSearch(queryState) {
  const params = new URLSearchParams();
  params.set('target', queryState.geneQuery);
  params.set('datasets', queryState.datasets.join(','));
  params.set('subtype', queryState.subtype);
  params.set('method', queryState.correlationMethod);
  params.set('apply_ccle_subtype', String(queryState.applySubtypeToCcle));
  params.set('survival_endpoint', queryState.survivalEndpoint);
  params.set('stage_feature', queryState.stageFeature);
  params.set('experimental', String(queryState.showExperimentalPanels));
  if (Object.keys(queryState.mutationFilters || {}).length) {
    params.set('mutation_filters', JSON.stringify(queryState.mutationFilters));
  }
  return params.toString();
}

function queryDisplayLabel(snapshot) {
  const targets = splitTargets(snapshot.geneQuery);
  const targetLabel = targets.length > 1 ? `${targets[0]} +${targets.length - 1}` : (targets[0] || 'Untitled');
  const datasetLabel = (snapshot.datasets || []).join('+') || 'No dataset';
  const subtypeLabel = snapshot.subtype || 'All';
  return `${targetLabel} | ${datasetLabel} | ${subtypeLabel}`;
}

function niceP(value) {
  if (value === null || value === undefined || Number.isNaN(value)) return 'NA';
  if (value === 0) return '< 1e-300';
  return value < 0.001 ? value.toExponential(2) : value.toFixed(4);
}

function niceR(value) {
  if (value === null || value === undefined || Number.isNaN(value)) return 'NA';
  return value.toFixed(3);
}

function summarizeDirection(block) {
  const strongestPositive = block?.top_positive?.[0];
  const strongestNegative = block?.top_negative?.[0];
  return {
    strongestPositive: strongestPositive
      ? `${strongestPositive.name} (${niceR(strongestPositive.r)})`
      : 'NA',
    strongestNegative: strongestNegative
      ? `${strongestNegative.name} (${niceR(strongestNegative.r)})`
      : 'NA',
  };
}

function formatCountMap(counts = {}) {
  const entries = Object.entries(counts);
  if (!entries.length) return 'NA';
  return entries.map(([key, value]) => `${key}: ${value}`).join(' | ');
}

function aggregateMutationCounts(feature, selectedDatasets) {
  const counts = {};
  selectedDatasets.forEach((datasetName) => {
    const datasetCounts = feature?.by_dataset?.[datasetName] || {};
    Object.entries(datasetCounts).forEach(([value, count]) => {
      counts[value] = (counts[value] || 0) + count;
    });
  });
  return counts;
}

function capabilityLabel(item) {
  if (!item) return '';
  const label = item.label || item.key;
  const datasets = item.available_datasets?.length ? ` [${item.available_datasets.join(', ')}]` : '';
  return `${label}${datasets}`;
}

function formatOptionalText(value) {
  if (value === null || value === undefined || value === '') return 'Not recorded';
  if (Array.isArray(value)) return value.length ? value.join(', ') : 'Not recorded';
  return String(value);
}

function MirrorBarChart({ negative = [], positive = [], leftColor, rightColor, leftLabel, rightLabel }) {
  const maxAbs = Math.max(
    0.15,
    ...negative.map((item) => Math.abs(item.r ?? 0)),
    ...positive.map((item) => Math.abs(item.r ?? 0)),
  );

  function renderColumn(items, color, label, side) {
    return (
      <div className={`mirror-chart__column mirror-chart__column--${side}`}>
        <div className="mirror-chart__heading">{label}</div>
        <div className="mirror-chart__rows">
          {items.map((item, index) => {
            const width = `${Math.max((Math.abs(item.r ?? 0) / maxAbs) * 100, 4)}%`;
            return (
              <div key={`${side}-${item.name}-${index}`} className="mirror-chart__row">
                <div className="mirror-chart__meta">
                  <span className="mirror-chart__value">{niceR(item.r)}</span>
                  <span className="mirror-chart__name" title={item.name}>
                    {item.name}
                  </span>
                </div>
                <div className={`mirror-chart__track mirror-chart__track--${side}`}>
                  <div className="mirror-chart__bar" style={{ width, backgroundColor: color }} />
                </div>
              </div>
            );
          })}
        </div>
      </div>
    );
  }

  return (
    <div className="chart-shell mirror-chart" role="img" aria-label={`${leftLabel}; ${rightLabel}`}>
      {renderColumn(negative, leftColor, leftLabel, 'left')}
      {renderColumn(positive, rightColor, rightLabel, 'right')}
    </div>
  );
}

function VolcanoPlot({ points = [], colorPositive, colorNegative }) {
  const width = 760;
  const height = 360;
  const left = 58;
  const right = width - 24;
  const bottom = height - 34;
  const top = 28;
  const xMin = -1;
  const xMax = 1;
  const yMax = Math.max(
    3,
    ...points.map((item) => Math.min(12, -Math.log10((item.p_value || 1e-12) + 1e-12))),
  );

  function xScale(value) {
    return left + ((value - xMin) / (xMax - xMin)) * (right - left);
  }

  function yScale(value) {
    return bottom - (value / yMax) * (bottom - top);
  }

  return (
    <div className="chart-shell">
      <svg viewBox={`0 0 ${width} ${height}`} className="chart-svg" role="img">
        <line x1={left} y1={bottom} x2={right} y2={bottom} className="axis-line" />
        <line x1={left} y1={top} x2={left} y2={bottom} className="axis-line" />
        <line x1={xScale(0)} y1={top} x2={xScale(0)} y2={bottom} className="axis-line axis-line--soft" />
        <text x={width / 2} y={height - 8} className="chart-caption" textAnchor="middle">
          Correlation coefficient
        </text>
        <text x="18" y={height / 2} className="chart-caption chart-caption--vertical" textAnchor="middle">
          -log10(p-value)
        </text>
        {[-1, -0.5, 0, 0.5, 1].map((value) => (
          <text key={value} x={xScale(value)} y={bottom + 18} className="axis-tick" textAnchor="middle">
            {value.toFixed(1)}
          </text>
        ))}
        {[0, 2, 4, 6, 8, 10, 12].map((value) => (
          value <= yMax ? (
            <text key={value} x={left - 10} y={yScale(value) + 4} className="axis-tick" textAnchor="end">
              {value}
            </text>
          ) : null
        ))}
        {points.map((point, index) => {
          const pScore = Math.min(12, -Math.log10((point.p_value || 1e-12) + 1e-12));
          const x = xScale(point.r || 0);
          const y = yScale(pScore);
          const fill = (point.r || 0) >= 0 ? colorPositive : colorNegative;
          return (
            <g key={`${point.name}-${index}`}>
              <circle cx={x} cy={y} r="6" fill={fill} opacity="0.82" />
              {index < 6 ? (
                <text x={x + 8} y={y - 8} className="chart-label">
                  {point.name}
                </text>
              ) : null}
            </g>
          );
        })}
      </svg>
    </div>
  );
}

function LineChart({ curves = [] }) {
  const width = 760;
  const height = 330;
  const left = 60;
  const right = width - 20;
  const top = 24;
  const bottom = height - 36;
  const maxTime = Math.max(1, ...curves.flatMap((curve) => curve.points.map((point) => point.time)));

  function xScale(value) {
    return left + (value / maxTime) * (right - left);
  }

  function yScale(value) {
    return bottom - value * (bottom - top);
  }

  return (
    <div className="chart-shell">
      <svg viewBox={`0 0 ${width} ${height}`} className="chart-svg" role="img">
        <line x1={left} y1={bottom} x2={right} y2={bottom} className="axis-line" />
        <line x1={left} y1={top} x2={left} y2={bottom} className="axis-line" />
        <text x={width / 2} y={height - 6} className="chart-caption" textAnchor="middle">
          Time
        </text>
        <text x="18" y={height / 2} className="chart-caption chart-caption--vertical" textAnchor="middle">
          Survival probability
        </text>
        {curves.map((curve, index) => {
          const color = index === 0 ? '#b34725' : '#1f6c7d';
          const path = curve.points
            .map((point, pointIndex) => `${pointIndex === 0 ? 'M' : 'L'} ${xScale(point.time)} ${yScale(point.survival_probability)}`)
            .join(' ');
          return (
            <g key={curve.label}>
              <path d={path} fill="none" stroke={color} strokeWidth="3.5" />
              <text x={right - 90} y={34 + index * 20} className="chart-label">
                {curve.label}
              </text>
              <circle cx={right - 106} cy={30 + index * 20} r="5" fill={color} />
            </g>
          );
        })}
      </svg>
    </div>
  );
}

function StageSummaryChart({ groups = [] }) {
  const width = 760;
  const height = 340;
  const left = 48;
  const right = width - 20;
  const top = 26;
  const bottom = height - 34;
  const allValues = groups.flatMap((group) => group.values || []);
  const maxValue = Math.max(1, ...allValues);
  const minValue = Math.min(0, ...allValues);

  function yScale(value) {
    return bottom - ((value - minValue) / (maxValue - minValue || 1)) * (bottom - top);
  }

  return (
    <div className="chart-shell">
      <svg viewBox={`0 0 ${width} ${height}`} className="chart-svg" role="img">
        <line x1={left} y1={bottom} x2={right} y2={bottom} className="axis-line" />
        <line x1={left} y1={top} x2={left} y2={bottom} className="axis-line" />
        {groups.map((group, index) => {
          const center = left + ((index + 0.5) / groups.length) * (right - left);
          return (
            <g key={group.label}>
              <line x1={center} y1={yScale(group.minimum)} x2={center} y2={yScale(group.maximum)} className="box-line" />
              <rect
                x={center - 26}
                y={yScale(group.q3)}
                width="52"
                height={Math.max(8, yScale(group.q1) - yScale(group.q3))}
                className="box-fill"
              />
              <line x1={center - 26} y1={yScale(group.median)} x2={center + 26} y2={yScale(group.median)} className="box-median" />
              <circle cx={center} cy={yScale(group.minimum)} r="4" className="box-dot" />
              <circle cx={center} cy={yScale(group.maximum)} r="4" className="box-dot" />
              <text x={center} y={bottom + 18} className="axis-tick" textAnchor="middle">
                {group.label}
              </text>
            </g>
          );
        })}
      </svg>
    </div>
  );
}

function DataTable({ title, rows = [], columns, emptyMessage = 'No rows available.' }) {
  return (
    <div className="table-shell">
      <div className="table-shell__header">
        <h4>{title}</h4>
        <span>{rows.length} rows</span>
      </div>
      <div className="table-scroll">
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
                <tr key={`${row.name || row.label || row.dataset || row.field}-${index}`}>
                  {columns.map((column) => (
                    <td key={column.key}>{column.render ? column.render(row) : row[column.key]}</td>
                  ))}
                </tr>
              ))
            ) : (
              <tr>
                <td colSpan={columns.length} className="table-empty">
                  {emptyMessage}
                </td>
              </tr>
            )}
          </tbody>
        </table>
      </div>
    </div>
  );
}

function StatusRibbon({ label, value }) {
  return (
    <div className="status-ribbon">
      <span>{label}</span>
      <strong>{value}</strong>
    </div>
  );
}

function confidenceLevelLabel(level) {
  switch (level) {
    case 'high':
      return 'Higher analytic confidence';
    case 'medium':
      return 'Moderate analytic confidence';
    case 'low':
      return 'Limited analytic confidence';
    default:
      return 'Analytic confidence';
  }
}

function confidenceReasonLabel(reason) {
  if (!reason) return '';
  if (reason.startsWith('sample_count=')) return `sample count ${reason.split('=')[1]}`;
  if (reason.startsWith('top_fdr=')) return `best FDR ${reason.split('=')[1]}`;
  if (reason.startsWith('log_rank_p=')) return `log-rank p ${reason.split('=')[1]}`;
  if (reason.startsWith('stage_groups=')) return `${reason.split('=')[1]} retained stage groups`;
  if (reason.startsWith('p_value=')) return `p-value ${reason.split('=')[1]}`;

  const labels = {
    no_result_rows: 'no retained result rows',
    pooled_multi_cohort: 'multi-cohort pooled view',
    warning_limited_interpretation: 'guardrail warnings are present',
    ccle_in_vitro_association: 'in vitro CCLE association panel',
    median_split_design: 'median-split grouping',
    cohort_specific_stage_encoding: 'cohort-specific stage encoding',
  };
  return labels[reason] || reason.replaceAll('_', ' ');
}

function ConfidenceBadge({ confidence }) {
  if (!confidence) return null;
  return (
    <span className={`confidence-badge confidence-badge--${confidence.level}`}>
      {confidenceLevelLabel(confidence.level)}
    </span>
  );
}

function ConfidenceNote({ confidence }) {
  if (!confidence) return null;
  return <p className="confidence-note">{confidence.reasons.map(confidenceReasonLabel).slice(0, 3).join(' | ')}</p>;
}

function consensusLabel(tier) {
  switch (tier) {
    case 'strong':
      return 'Strong';
    case 'moderate':
      return 'Moderate';
    case 'weak':
      return 'Weak';
    case 'discordant':
      return 'Discordant';
    case 'single_dataset':
      return 'Single dataset';
    default:
      return 'NA';
  }
}

function ConsensusBadge({ row }) {
  if (!row?.consensus_tier) return <span>NA</span>;
  const supportive = row.replicated_in_datasets || [];
  const tested = row.tested_in_datasets || [];
  const supportFraction = row.consensus_support_fraction !== null && row.consensus_support_fraction !== undefined
    ? `${Math.round(row.consensus_support_fraction * 100)}% support`
    : 'support NA';
  const cohortNote = supportive.length ? supportive.join(' + ') : tested.join(' + ') || 'NA';
  return (
    <div className="replication-cell">
      <span className={`consensus-badge consensus-badge--${row.consensus_tier}`}>
        {consensusLabel(row.consensus_tier)}
      </span>
      <span className="replication-note">{supportFraction} | {cohortNote}</span>
    </div>
  );
}

function SupportNote({ row }) {
  if (!row?.support_note) return <span>Stable</span>;
  return (
    <div className="support-cell">
      <span className="support-cell__n">n={row.n ?? 'NA'}</span>
      <span className="support-cell__note">{row.support_note}</span>
    </div>
  );
}

function DatasetSupportGrid({ support = {} }) {
  const items = Object.entries(support);
  if (!items.length) return null;

  return (
    <div className="support-grid">
      {items.map(([datasetName, item]) => (
        <article key={datasetName} className="support-card">
          <div className="support-card__header">
            <strong>{datasetName}</strong>
            <span>{item.sample_count || 0} samples</span>
          </div>
          {item.error ? (
            <p className="support-card__error">{item.error}</p>
          ) : (
            <>
              <p className="support-card__copy">
                Target: {(item.target_resolution?.resolved_items || []).join(', ') || 'NA'}
              </p>
              <p className="support-card__copy">
                Gene: {summarizeDirection(item.gene_gene).strongestPositive} | {summarizeDirection(item.gene_gene).strongestNegative}
              </p>
              <p className="support-card__copy">
                Pathway: {summarizeDirection(item.gene_pathway).strongestPositive} | {summarizeDirection(item.gene_pathway).strongestNegative}
              </p>
            </>
          )}
        </article>
      ))}
    </div>
  );
}

function App() {
  const initialQueryState = readInitialQueryState();
  const [manifest, setManifest] = useState(defaultManifest);
  const [geneQuery, setGeneQuery] = useState(initialQueryState.geneQuery);
  const [geneOptions, setGeneOptions] = useState([]);
  const [datasets, setDatasets] = useState(initialQueryState.datasets);
  const [subtype, setSubtype] = useState(initialQueryState.subtype);
  const [subtypes, setSubtypes] = useState(['All', 'LumA', 'LumB', 'HER2', 'Basal-like', 'Normal', 'Unassigned/Unknown']);
  const [correlationMethod, setCorrelationMethod] = useState(initialQueryState.correlationMethod);
  const [applySubtypeToCcle, setApplySubtypeToCcle] = useState(initialQueryState.applySubtypeToCcle);
  const [survivalEndpoint, setSurvivalEndpoint] = useState(initialQueryState.survivalEndpoint);
  const [survivalEndpoints, setSurvivalEndpoints] = useState([
    { key: 'OS', label: 'OS', available_datasets: ['TCGA', 'METABRIC'] },
  ]);
  const [stageFeature, setStageFeature] = useState(initialQueryState.stageFeature);
  const [stageFeatures, setStageFeatures] = useState([
    { key: 'overall_stage', label: 'Overall Stage', available_datasets: ['TCGA', 'METABRIC'] },
  ]);
  const [mutationFeatures, setMutationFeatures] = useState([]);
  const [mutationFilters, setMutationFilters] = useState(initialQueryState.mutationFilters);
  const [loading, setLoading] = useState(false);
  const [activeDownload, setActiveDownload] = useState('');
  const [error, setError] = useState('');
  const [shareMessage, setShareMessage] = useState('');
  const [correlation, setCorrelation] = useState(null);
  const [survival, setSurvival] = useState(null);
  const [stage, setStage] = useState(null);
  const [druggability, setDruggability] = useState(null);
  const [showExperimentalPanels, setShowExperimentalPanels] = useState(initialQueryState.showExperimentalPanels);
  const [runningSurvival, setRunningSurvival] = useState(false);
  const [runningStage, setRunningStage] = useState(false);
  const [recentQueries, setRecentQueries] = useState(readRecentQueries);
  const [sectionErrors, setSectionErrors] = useState({
    survival: '',
    stage: '',
    druggability: '',
  });

  const deferredGeneQuery = useDeferredValue(geneQuery);
  const targetItems = splitTargets(geneQuery);
  const targetType = targetItems.length > 1 ? 'signature' : 'gene';
  const availableSurvivalEndpoints = survivalEndpoints.filter(
    (item) => !item.available_datasets || item.available_datasets.some((datasetName) => datasets.includes(datasetName)),
  );
  const availableStageFeatures = stageFeatures.filter(
    (item) => !item.available_datasets || item.available_datasets.some((datasetName) => datasets.includes(datasetName)),
  );
  const availableMutationFeatures = mutationFeatures.filter((feature) =>
    (feature.available_datasets || []).some((datasetName) => datasets.includes(datasetName)),
  );

  useEffect(() => {
    apiGet('/api/v1/metadata/manifest').then(setManifest).catch(() => setManifest(defaultManifest));
    apiGet('/api/v1/metadata/subtypes')
      .then((payload) => setSubtypes(payload.canonical_subtypes))
      .catch(() => undefined);
    apiGet('/api/v1/metadata/stage-features')
      .then((payload) => setStageFeatures(payload.items))
      .catch(() => undefined);
    apiGet('/api/v1/metadata/survival-endpoints')
      .then((payload) => setSurvivalEndpoints(payload.items || []))
      .catch(() => undefined);
    apiGet('/api/v1/metadata/mutation-features')
      .then((payload) => setMutationFeatures(payload.items || []))
      .catch(() => undefined);
  }, []);

  useEffect(() => {
    if (availableSurvivalEndpoints.length && !availableSurvivalEndpoints.some((item) => item.key === survivalEndpoint)) {
      setSurvivalEndpoint(availableSurvivalEndpoints[0].key);
    }
  }, [availableSurvivalEndpoints, survivalEndpoint]);

  useEffect(() => {
    if (availableStageFeatures.length && !availableStageFeatures.some((item) => item.key === stageFeature)) {
      setStageFeature(availableStageFeatures[0].key);
    }
  }, [availableStageFeatures, stageFeature]);

  useEffect(() => {
    const allowedFields = new Set(
      mutationFeatures
        .filter((feature) => (feature.available_datasets || []).some((datasetName) => datasets.includes(datasetName)))
        .map((feature) => feature.field),
    );
    setMutationFilters((current) => {
      const next = Object.fromEntries(Object.entries(current).filter(([field]) => allowedFields.has(field)));
      return Object.keys(next).length === Object.keys(current).length ? current : next;
    });
  }, [datasets, mutationFeatures]);

  useEffect(() => {
    if (!deferredGeneQuery.trim()) {
      setGeneOptions([]);
      return;
    }
    const query = splitTargets(deferredGeneQuery)[0] || deferredGeneQuery.trim();
    apiGet(`/api/v1/metadata/genes?q=${encodeURIComponent(query)}&limit=12`)
      .then((payload) => {
        startTransition(() => {
          setGeneOptions(payload.items || []);
        });
      })
      .catch(() => undefined);
  }, [deferredGeneQuery]);

  function currentQueryState() {
    return {
      geneQuery,
      datasets,
      subtype,
      correlationMethod,
      applySubtypeToCcle,
      survivalEndpoint,
      stageFeature,
      mutationFilters,
      showExperimentalPanels,
    };
  }

  function loadQuerySnapshot(snapshot) {
    if (!snapshot) return;
    setGeneQuery(snapshot.geneQuery || DEFAULT_QUERY_STATE.geneQuery);
    setDatasets(Array.isArray(snapshot.datasets) && snapshot.datasets.length ? snapshot.datasets : DEFAULT_QUERY_STATE.datasets);
    setSubtype(snapshot.subtype || DEFAULT_QUERY_STATE.subtype);
    setCorrelationMethod(snapshot.correlationMethod || DEFAULT_QUERY_STATE.correlationMethod);
    setApplySubtypeToCcle(snapshot.applySubtypeToCcle ?? DEFAULT_QUERY_STATE.applySubtypeToCcle);
    setSurvivalEndpoint(snapshot.survivalEndpoint || DEFAULT_QUERY_STATE.survivalEndpoint);
    setStageFeature(snapshot.stageFeature || DEFAULT_QUERY_STATE.stageFeature);
    setMutationFilters(snapshot.mutationFilters && typeof snapshot.mutationFilters === 'object' ? snapshot.mutationFilters : {});
    setShowExperimentalPanels(Boolean(snapshot.showExperimentalPanels));
    setShareMessage('Loaded a recent query. Re-run analysis to refresh outputs.');
  }

  useEffect(() => {
    if (typeof window === 'undefined') return;
    const nextSearch = buildShareableSearch(currentQueryState());
    const nextUrl = `${window.location.pathname}?${nextSearch}`;
    window.history.replaceState(null, '', nextUrl);
  }, [
    geneQuery,
    datasets,
    subtype,
    correlationMethod,
    applySubtypeToCcle,
    survivalEndpoint,
    stageFeature,
    mutationFilters,
    showExperimentalPanels,
  ]);

  function buildAnalysisRequest({ includeFullResults = false } = {}) {
    return {
      target_type: targetType,
      target_items: targetItems,
      datasets,
      subtype,
      mutation_filters: mutationFilters,
      correlation_method: correlationMethod,
      apply_subtype_to_ccle: applySubtypeToCcle,
      include_full_results: includeFullResults,
      top_n: 10,
    };
  }

  function rememberSuccessfulQuery(extra = {}) {
    const entry = {
      id: `${Date.now()}`,
      saved_at: new Date().toISOString(),
      snapshot: currentQueryState(),
      summary: queryDisplayLabel(currentQueryState()),
      ...extra,
    };
    setRecentQueries((current) => {
      const deduped = current.filter((item) =>
        JSON.stringify(item.snapshot) !== JSON.stringify(entry.snapshot),
      );
      const next = [entry, ...deduped].slice(0, MAX_QUERY_HISTORY);
      persistRecentQueries(next);
      return next;
    });
  }

  async function runAnalysis() {
    if (!targetItems.length) {
      setError('Enter at least one gene symbol.');
      return;
    }
    setLoading(true);
    setError('');
    setSurvival(null);
    setStage(null);
    setSectionErrors({ survival: '', stage: '', druggability: '' });
    const request = buildAnalysisRequest();

    try {
      const nextSectionErrors = {
        survival: '',
        stage: '',
        druggability: '',
      };

      const correlationPayload = await apiPost('/api/v1/analyze/correlation', request);
      setCorrelation(correlationPayload);
      rememberSuccessfulQuery({
        patient_sample_count: correlationPayload.cohort_definition?.patient_sample_count,
        top_gene: summarizeDirection(correlationPayload.result.gene_gene).strongestPositive,
      });

      const topGenes = [
        ...correlationPayload.result.gene_gene.top_positive.slice(0, 8).map((item) => item.name),
        ...correlationPayload.result.gene_gene.top_negative.slice(0, 8).map((item) => item.name),
      ];
      const topPathways = [
        ...correlationPayload.result.gene_pathway.top_positive.slice(0, 6).map((item) => item.name),
        ...correlationPayload.result.gene_pathway.top_negative.slice(0, 6).map((item) => item.name),
      ];

      try {
        const druggabilityPayload = await apiPost('/api/v1/analyze/druggability', {
          genes: [...targetItems, ...topGenes],
          pathways: topPathways,
        });
        setDruggability(druggabilityPayload);
      } catch (druggabilityError) {
        setDruggability(null);
        nextSectionErrors.druggability = druggabilityError.message || 'Interaction summary failed.';
      }
      setSectionErrors(nextSectionErrors);
    } catch (analysisError) {
      setCorrelation(null);
      setSurvival(null);
      setStage(null);
      setDruggability(null);
      setSectionErrors({ survival: '', stage: '', druggability: '' });
      setError(analysisError.message || 'Analysis failed.');
    } finally {
      setLoading(false);
    }
  }

  async function runSurvivalAnalysis() {
    if (!correlation) {
      setSectionErrors((current) => ({
        ...current,
        survival: 'Run Analyze cohort first, then opt in to the survival panel.',
      }));
      return;
    }
    setRunningSurvival(true);
    setSectionErrors((current) => ({ ...current, survival: '' }));
    try {
      const payload = await apiPost('/api/v1/analyze/survival', {
        ...buildAnalysisRequest(),
        survival_endpoint: survivalEndpoint,
      });
      setSurvival(payload);
    } catch (survivalError) {
      setSurvival(null);
      setSectionErrors((current) => ({
        ...current,
        survival: survivalError.message || 'Survival analysis failed.',
      }));
    } finally {
      setRunningSurvival(false);
    }
  }

  async function runStageAnalysis() {
    if (!correlation) {
      setSectionErrors((current) => ({
        ...current,
        stage: 'Run Analyze cohort first, then opt in to the stage panel.',
      }));
      return;
    }
    setRunningStage(true);
    setSectionErrors((current) => ({ ...current, stage: '' }));
    try {
      const payload = await apiPost('/api/v1/analyze/stage', {
        ...buildAnalysisRequest(),
        stage_feature: stageFeature,
      });
      setStage(payload);
    } catch (stageError) {
      setStage(null);
      setSectionErrors((current) => ({
        ...current,
        stage: stageError.message || 'Stage analysis failed.',
      }));
    } finally {
      setRunningStage(false);
    }
  }

  async function downloadCorrelationBlock(blockName, filename) {
    if (!targetItems.length) return;
    setActiveDownload(blockName);
    try {
      const payload = await apiPost('/api/v1/analyze/correlation', buildAnalysisRequest({ includeFullResults: true }));
      const rows = payload.result?.[blockName]?.full_results || [];
      if (!rows.length) {
        throw new Error('No rows available for download.');
      }
      triggerDownload(filename, encodeCsv(rows));
    } catch (downloadError) {
      setError(downloadError.message || 'Unable to download CSV.');
    } finally {
      setActiveDownload('');
    }
  }

  async function downloadResultBundle() {
    if (!targetItems.length) {
      setError('Enter at least one gene symbol before exporting a bundle.');
      return;
    }
    setActiveDownload('bundle');
    setShareMessage('');
    try {
      const correlationPayload = await apiPost(
        '/api/v1/analyze/correlation',
        buildAnalysisRequest({ includeFullResults: true }),
      );
      const timestamp = new Date().toISOString();
      const fileStem = `${slugifyName(queryDisplayLabel(currentQueryState()))}_${timestamp.slice(0, 10)}`;
      const bundlePayload = {
        exported_at: timestamp,
        api_base: API_BASE,
        query_state: currentQueryState(),
        manifest,
        correlation: correlationPayload,
        survival,
        stage,
        druggability,
      };
      triggerJsonDownload(`${fileStem}_bundle.json`, bundlePayload);
      triggerJsonDownload(`${fileStem}_request.json`, {
        request: correlationPayload.request,
        generated_at: timestamp,
        cohort_definition: correlationPayload.cohort_definition,
        warnings: correlationPayload.warnings,
        data_sources: correlationPayload.data_sources,
      });

      const blockDownloads = [
        ['gene_gene', 'coexpressed_genes'],
        ['gene_pathway', 'correlated_pathways'],
        ['gene_drug', 'ccle_drug_associations'],
      ];
      blockDownloads.forEach(([blockName, prefix]) => {
        const rows = correlationPayload.result?.[blockName]?.full_results || [];
        if (rows.length) {
          triggerDownload(`${fileStem}_${prefix}.csv`, encodeCsv(rows));
        }
      });
      setShareMessage('Downloaded bundle JSON plus available CSV blocks for the current query.');
    } catch (bundleError) {
      setError(bundleError.message || 'Unable to export the current result bundle.');
    } finally {
      setActiveDownload('');
    }
  }

  async function copyShareableLink() {
    try {
      const url = `${window.location.origin}${window.location.pathname}?${buildShareableSearch(currentQueryState())}`;
      await navigator.clipboard.writeText(url);
      setShareMessage('Copied shareable query URL to the clipboard.');
    } catch {
      setShareMessage('Unable to copy automatically. You can still copy the URL from the browser address bar.');
    }
  }

  const pathwayPoints = correlation
    ? [
        ...correlation.result.gene_pathway.top_positive,
        ...correlation.result.gene_pathway.top_negative,
      ]
    : [];

  const geneSummary = correlation ? summarizeDirection(correlation.result.gene_gene) : null;
  const pathwaySummary = correlation ? summarizeDirection(correlation.result.gene_pathway) : null;
  const drugSummary = correlation ? summarizeDirection(correlation.result.gene_drug) : null;
  const patientSupport = correlation?.result?.patient_dataset_support || {};
  const geneConsensusSummary = correlation?.result?.gene_gene?.consensus_summary || {};
  const pathwayConsensusSummary = correlation?.result?.gene_pathway?.consensus_summary || {};
  const patientBreakdown = correlation?.cohort_definition?.patient_dataset_breakdown || [];
  const survivalBreakdown = survival?.cohort_definition?.analysis_dataset_breakdown || [];
  const stageBreakdown = stage?.cohort_definition?.analysis_dataset_breakdown || [];
  const panelReadiness = manifest.panel_readiness || { trusted: [], experimental: [] };
  const geneConfidence = correlation?.result?.gene_gene?.confidence;
  const pathwayConfidence = correlation?.result?.gene_pathway?.confidence;
  const drugConfidence = correlation?.result?.gene_drug?.confidence;
  const survivalConfidence = survival?.result?.confidence;
  const stageConfidence = stage?.result?.confidence;
  const clinicalGuardrails = manifest.clinical_guardrails || {};
  const datasetProvenanceRows = (manifest.datasets || []).map((dataset) => ({
    name: dataset.name,
    source_portal: dataset.provenance?.source_portal || 'Not recorded',
    source_version: dataset.provenance?.source_version || 'Not recorded',
    download_date: dataset.provenance?.download_date || 'Not recorded',
    local_files: formatOptionalText(dataset.provenance?.local_files),
    processing_summary: dataset.provenance?.processing_summary || dataset.provenance?.subtype_semantics || 'Not recorded',
  }));
  const knowledgeProvenanceRows = Object.entries(manifest.knowledge_layers?.provenance || {}).map(([layerName, item]) => ({
    layer: layerName,
    source_name: item.source_name || 'Not recorded',
    source_version: item.source_version || 'Not recorded',
    download_date: item.download_date || 'Not recorded',
    local_files: formatOptionalText(item.local_files),
    processing_summary: item.processing_summary || 'Not recorded',
  }));
  const mutationFilterNote = availableMutationFeatures[0]?.description || '';
  const recentQueryRows = recentQueries.map((item) => ({
    ...item,
    label: item.summary || queryDisplayLabel(item.snapshot || DEFAULT_QUERY_STATE),
    patient_sample_count: item.patient_sample_count || 'NA',
    top_gene: item.top_gene || 'NA',
  }));

  return (
    <div className="page">
      <header className="hero-panel">
        <div className="hero-panel__copy">
          <p className="eyebrow">Breast Cancer Atlas</p>
          <h1>Exploratory matrix views for expression, pathways, drug response, survival, and stage.</h1>
          <p className="hero-panel__lead">
            Built for VM-resident execution: matrices stay warm in memory, schemas stay explicit for agents, and pooled
            patient views remain clearly labeled as exploratory rather than batch-adjusted cohort inference.
          </p>
        </div>
        <div className="hero-panel__metrics">
          <StatusRibbon label="Deployment" value={manifest.runtime_profile.deployment} />
          <StatusRibbon label="Query Model" value={manifest.runtime_profile.query_model} />
          <StatusRibbon label="Patient Pooling" value="Exploratory, not batch-adjusted" />
        </div>
      </header>

      <section className="research-banner">
        <p className="research-banner__eyebrow">Research Use Only</p>
        <p>
          {clinicalGuardrails.research_use_only ||
            'This dashboard is for exploratory research use. It is not a diagnostic device, not a clinical decision-support tool, and not a treatment recommendation engine.'}
        </p>
      </section>

      <section className="section-card">
        <div className="section-card__header">
          <div>
            <p className="section-label">Provenance</p>
            <h2>Data And Annotation Provenance</h2>
            <p>Visible analysis labels should be read in the context of their source portal, retained asset files, and preprocessing summary.</p>
          </div>
        </div>
        <p className="annotation-note">
          {clinicalGuardrails.patient_subtype_note ||
            'Patient subtype labels are transcriptomic analysis labels rather than pathology biomarker calls.'}
        </p>
        <div className="section-grid">
          <DataTable
            title="Loaded datasets"
            rows={datasetProvenanceRows}
            columns={[
              { key: 'name', label: 'Dataset' },
              { key: 'source_portal', label: 'Source portal' },
              { key: 'source_version', label: 'Version' },
              { key: 'download_date', label: 'Download date' },
              { key: 'local_files', label: 'Local files' },
              { key: 'processing_summary', label: 'Processing summary' },
            ]}
          />
          <DataTable
            title="Knowledge layers"
            rows={knowledgeProvenanceRows}
            columns={[
              { key: 'layer', label: 'Layer' },
              { key: 'source_name', label: 'Source' },
              { key: 'source_version', label: 'Version' },
              { key: 'download_date', label: 'Download date' },
              { key: 'local_files', label: 'Local files' },
              { key: 'processing_summary', label: 'Processing summary' },
            ]}
          />
        </div>
      </section>

      <section className="control-deck">
        <div className="control-card control-card--wide">
          <label htmlFor="target-input">Target gene or signature</label>
          <textarea
            id="target-input"
            rows="4"
            value={geneQuery}
            onChange={(event) => setGeneQuery(event.target.value)}
            placeholder="ERBB2 or multi-gene signature, separated by commas / new lines"
          />
          <div className="autocomplete-strip">
            {geneOptions.map((option) => (
              <button key={option} type="button" onClick={() => setGeneQuery(option)} className="chip">
                {option}
              </button>
            ))}
          </div>
          <p className="control-note">
            {targetType === 'signature'
              ? `Signature mode uses an ssGSEA-like rank score across ${targetItems.length} genes.`
              : 'Single-gene mode uses the raw expression profile as the target variable.'}
          </p>
        </div>

        <div className="control-card">
          <label>Patient datasets</label>
          <div className="checkbox-grid">
            {['TCGA', 'METABRIC'].map((datasetName) => (
              <label key={datasetName} className="toggle">
                <input
                  type="checkbox"
                  checked={datasets.includes(datasetName)}
                  onChange={(event) => {
                    if (event.target.checked) {
                      setDatasets((current) => [...new Set([...current, datasetName])]);
                    } else {
                      setDatasets((current) => current.filter((item) => item !== datasetName));
                    }
                  }}
                />
                <span>{datasetName}</span>
              </label>
            ))}
          </div>

          <label>Transcriptomic patient subtype</label>
          <select value={subtype} onChange={(event) => setSubtype(event.target.value)}>
            {subtypes.map((item) => (
              <option key={item} value={item}>
                {item}
              </option>
            ))}
          </select>

          <label>Correlation method</label>
          <select value={correlationMethod} onChange={(event) => setCorrelationMethod(event.target.value)}>
            <option value="pearson">Pearson</option>
            <option value="spearman">Spearman</option>
          </select>

          <label className="toggle toggle--inline">
            <input
              type="checkbox"
              checked={applySubtypeToCcle}
              onChange={(event) => setApplySubtypeToCcle(event.target.checked)}
            />
            <span>Apply transcriptomic subtype proxy to CCLE drug view</span>
          </label>
          <p className="control-note">
            Patient filters use transcriptomic subtype labels. When applied to CCLE, the same label is treated as a
            heuristic cell-line subtype proxy rather than a direct patient-equivalent subtype call.
          </p>

          <label>Advanced filters</label>
          <div className="filter-grid">
            {availableMutationFeatures.length ? (
              availableMutationFeatures.map((feature) => {
                const valueCounts = aggregateMutationCounts(feature, datasets);
                const values = Object.keys(valueCounts).sort();
                return (
                  <div key={feature.field} className="filter-row">
                    <span title={feature.description || feature.field}>{feature.label || feature.field}</span>
                    <select
                      value={mutationFilters[feature.field] || ''}
                      onChange={(event) => {
                        const nextValue = event.target.value;
                        setMutationFilters((current) => {
                          const next = { ...current };
                          if (!nextValue) {
                            delete next[feature.field];
                          } else {
                            next[feature.field] = nextValue;
                          }
                          return next;
                        });
                      }}
                    >
                      <option value="">Any</option>
                      {values.map((value) => (
                        <option key={`${feature.field}-${value}`} value={value}>
                          {value} (n={valueCounts[value]})
                        </option>
                      ))}
                    </select>
                  </div>
                );
              })
            ) : (
              <p className="control-note">No mutation filters are available for the selected datasets.</p>
            )}
          </div>
          {mutationFilterNote ? (
            <p className="control-note">
              {mutationFilterNote}
            </p>
          ) : null}
        </div>

        <div className="control-card">
          <label>Survival endpoint</label>
          <select value={survivalEndpoint} onChange={(event) => setSurvivalEndpoint(event.target.value)}>
            {availableSurvivalEndpoints.map((item) => (
              <option key={item.key} value={item.key}>
                {capabilityLabel(item)}
              </option>
            ))}
          </select>

          <label>Stage feature</label>
          <select value={stageFeature} onChange={(event) => setStageFeature(event.target.value)}>
            {availableStageFeatures.map((item) => (
              <option key={item.key} value={item.key}>
                {capabilityLabel(item)}
              </option>
            ))}
          </select>

          <button type="button" className="analyze-button" onClick={runAnalysis} disabled={loading || datasets.length === 0}>
            {loading ? 'Running analysis...' : 'Analyze cohort'}
          </button>
          <p className="control-note">Endpoint and stage options are metadata-driven. If a dataset does not support a field, it is excluded here instead of failing silently later.</p>
        </div>
      </section>

      <section className="section-card">
        <div className="section-card__header">
          <div>
            <p className="section-label">Query Workflow</p>
            <h2>Share, Export, And Revisit Queries</h2>
            <p>Persist the current query in the URL, export a provenance-rich result bundle, or reload a recent query without retyping every filter.</p>
          </div>
          <div className="button-row">
            <button type="button" className="ghost-button" onClick={copyShareableLink}>
              Copy shareable query link
            </button>
            <button
              type="button"
              className="ghost-button"
              onClick={downloadResultBundle}
              disabled={activeDownload === 'bundle' || !targetItems.length}
            >
              {activeDownload === 'bundle' ? 'Preparing bundle...' : 'Download result bundle'}
            </button>
          </div>
        </div>
        <p className="annotation-note">
          Bundle export downloads a JSON package plus any available full-result CSV blocks for the current query. The URL tracks targets, cohort filters, mutation filters, and experimental-panel visibility.
        </p>
        {shareMessage ? <p className="control-note">{shareMessage}</p> : null}
        <DataTable
          title="Recent successful queries"
          rows={recentQueryRows}
          columns={[
            { key: 'label', label: 'Query' },
            { key: 'saved_at', label: 'Saved', render: (row) => new Date(row.saved_at).toLocaleString() },
            { key: 'patient_sample_count', label: 'Patient n' },
            { key: 'top_gene', label: 'Top gene' },
            {
              key: 'load',
              label: 'Action',
              render: (row) => (
                <button type="button" className="table-action" onClick={() => loadQuerySnapshot(row.snapshot)}>
                  Load
                </button>
              ),
            },
          ]}
          emptyMessage="Run a query once and it will appear here for quick replay."
        />
      </section>

      {error ? <div className="feedback feedback--error">{error}</div> : null}

      <section className="section-card">
        <div className="section-card__header">
          <div>
            <p className="section-label">Panel Status</p>
            <h2>Current Analytic Confidence</h2>
            <p>The current build has a core exploratory layer. Higher-risk panels stay available, but are separated below as opt-in experimental outputs.</p>
          </div>
          <button
            type="button"
            className="ghost-button"
            onClick={() => setShowExperimentalPanels((current) => !current)}
          >
            {showExperimentalPanels ? 'Hide experimental panels' : 'Enable experimental panels'}
          </button>
        </div>
        <p className="annotation-note">
          Survival and stage are not run by <strong>Analyze cohort</strong>. Enable the experimental area, then launch those
          panels explicitly if you want them for the current cohort.
        </p>
        <div className="section-grid">
          <DataTable
            title="Core exploratory panels"
            rows={panelReadiness.trusted || []}
            columns={[
              { key: 'label', label: 'Panel' },
              { key: 'reason', label: 'Reason' },
            ]}
          />
          <DataTable
            title="Opt-in experimental panels"
            rows={panelReadiness.experimental || []}
            columns={[
              { key: 'label', label: 'Panel' },
              { key: 'reason', label: 'Reason' },
            ]}
          />
        </div>
      </section>

      {correlation ? (
        <>
          <section className="summary-grid">
            <StatusRibbon label="Patient samples" value={String(correlation.cohort_definition.patient_sample_count)} />
            <StatusRibbon label="CCLE lines" value={String(correlation.cohort_definition.ccle_sample_count)} />
            <StatusRibbon
              label="Patient cohorts"
              value={(correlation.cohort_definition.contributing_patient_datasets || []).join(' + ') || 'NA'}
            />
            <StatusRibbon label="Top gene association" value={geneSummary?.strongestPositive || 'NA'} />
          </section>

          {correlation.warnings?.length ? (
            <section className="feedback feedback--warning">
              {correlation.warnings.map((warning) => (
                <p key={warning}>{warning}</p>
              ))}
            </section>
          ) : null}

          <section className="section-card">
            <div className="section-card__header">
              <div>
                <p className="section-label">Support</p>
                <h2>Patient Dataset Support</h2>
                <p>Pooled patient results are shown below, but each cohort summary is computed independently with the same request.</p>
              </div>
            </div>
            <p className="annotation-note">
              Pooled patient-table replication tags require the same direction with FDR at or below 0.05 in every contributing
              patient dataset. Pooled patient gene and pathway hits are ranked by cross-cohort consensus before raw pooled effect size.
            </p>
            <DatasetSupportGrid support={patientSupport} />
            <DataTable
              title="Patient dataset breakdown"
              rows={patientBreakdown}
              columns={[
                { key: 'dataset', label: 'Dataset' },
                { key: 'sample_count', label: 'n' },
                { key: 'subtype_counts', label: 'Subtype counts', render: (row) => formatCountMap(row.subtype_counts) },
              ]}
            />
          </section>

          <section className="section-card">
            <div className="section-card__header">
              <div>
                <p className="section-label">Section 1</p>
                <h2>Co-expressed Genes</h2>
                <ConfidenceBadge confidence={geneConfidence} />
                <ConfidenceNote confidence={geneConfidence} />
                <p>
                  Strongest positive: <strong>{geneSummary?.strongestPositive || 'NA'}</strong> | Strongest negative:{' '}
                  <strong>{geneSummary?.strongestNegative || 'NA'}</strong>
                </p>
              </div>
              <button
                type="button"
                className="ghost-button"
                onClick={() => downloadCorrelationBlock('gene_gene', 'coexpressed_genes.csv')}
                disabled={activeDownload === 'gene_gene'}
              >
                {activeDownload === 'gene_gene' ? 'Preparing CSV...' : 'Download full gene list'}
              </button>
            </div>
            {geneConsensusSummary.available ? (
              <div className="summary-grid summary-grid--tight">
                <StatusRibbon label="Strong consensus" value={String(geneConsensusSummary.strong || 0)} />
                <StatusRibbon label="Moderate consensus" value={String(geneConsensusSummary.moderate || 0)} />
                <StatusRibbon label="Weak consensus" value={String(geneConsensusSummary.weak || 0)} />
                <StatusRibbon label="Discordant" value={String(geneConsensusSummary.discordant || 0)} />
              </div>
            ) : null}
            <MirrorBarChart
              negative={correlation.result.gene_gene.top_negative}
              positive={correlation.result.gene_gene.top_positive}
              leftColor="#1f6c7d"
              rightColor="#c95a32"
              leftLabel="Top negative correlations"
              rightLabel="Top positive correlations"
            />
            <div className="section-grid">
              <DataTable
                title="Negative genes"
                rows={correlation.result.gene_gene.top_negative}
                columns={[
                  { key: 'name', label: 'Gene' },
                  { key: 'consensus_tier', label: 'Consensus', render: (row) => <ConsensusBadge row={row} /> },
                  { key: 'n', label: 'n', render: (row) => row.n ?? 'NA' },
                  { key: 'r', label: 'R', render: (row) => niceR(row.r) },
                  { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
                  { key: 'interaction_tier', label: 'DGIdb annotation tier', render: (row) => row.interaction_tier || 'none' },
                ]}
              />
              <DataTable
                title="Positive genes"
                rows={correlation.result.gene_gene.top_positive}
                columns={[
                  { key: 'name', label: 'Gene' },
                  { key: 'consensus_tier', label: 'Consensus', render: (row) => <ConsensusBadge row={row} /> },
                  { key: 'n', label: 'n', render: (row) => row.n ?? 'NA' },
                  { key: 'r', label: 'R', render: (row) => niceR(row.r) },
                  { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
                  {
                    key: 'is_druggable',
                    label: 'DGIdb annotation',
                    render: (row) => (row.is_druggable ? 'Yes' : 'No'),
                  },
                ]}
              />
            </div>
          </section>

          <section className="section-card">
            <div className="section-card__header">
              <div>
                <p className="section-label">Section 2</p>
                <h2>Correlated Pathways</h2>
                <ConfidenceBadge confidence={pathwayConfidence} />
                <ConfidenceNote confidence={pathwayConfidence} />
                <p>
                  Strongest positive: <strong>{pathwaySummary?.strongestPositive || 'NA'}</strong> | Strongest negative:{' '}
                  <strong>{pathwaySummary?.strongestNegative || 'NA'}</strong>
                </p>
              </div>
              <button
                type="button"
                className="ghost-button"
                onClick={() => downloadCorrelationBlock('gene_pathway', 'correlated_pathways.csv')}
                disabled={activeDownload === 'gene_pathway'}
              >
                {activeDownload === 'gene_pathway' ? 'Preparing CSV...' : 'Download full pathway list'}
              </button>
            </div>
            {pathwayConsensusSummary.available ? (
              <div className="summary-grid summary-grid--tight">
                <StatusRibbon label="Strong consensus" value={String(pathwayConsensusSummary.strong || 0)} />
                <StatusRibbon label="Moderate consensus" value={String(pathwayConsensusSummary.moderate || 0)} />
                <StatusRibbon label="Weak consensus" value={String(pathwayConsensusSummary.weak || 0)} />
                <StatusRibbon label="Discordant" value={String(pathwayConsensusSummary.discordant || 0)} />
              </div>
            ) : null}
            <VolcanoPlot points={pathwayPoints} colorPositive="#c95a32" colorNegative="#1f6c7d" />
            <div className="section-grid">
              <DataTable
                title="Negative pathways"
                rows={correlation.result.gene_pathway.top_negative}
                columns={[
                  { key: 'name', label: 'Pathway' },
                  { key: 'consensus_tier', label: 'Consensus', render: (row) => <ConsensusBadge row={row} /> },
                  { key: 'n', label: 'n', render: (row) => row.n ?? 'NA' },
                  { key: 'r', label: 'R', render: (row) => niceR(row.r) },
                  { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
                ]}
              />
              <DataTable
                title="Positive pathways"
                rows={correlation.result.gene_pathway.top_positive}
                columns={[
                  { key: 'name', label: 'Pathway' },
                  { key: 'consensus_tier', label: 'Consensus', render: (row) => <ConsensusBadge row={row} /> },
                  { key: 'n', label: 'n', render: (row) => row.n ?? 'NA' },
                  { key: 'r', label: 'R', render: (row) => niceR(row.r) },
                  { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
                  {
                    key: 'is_druggable',
                    label: 'DGIdb annotation',
                    render: (row) => (row.is_druggable ? 'Yes' : 'No'),
                  },
                ]}
              />
            </div>
          </section>

          <section className="section-card">
            <div className="section-card__header">
              <div>
                <p className="section-label">Section 3</p>
                <h2>CCLE Drug Response Associations</h2>
                <ConfidenceBadge confidence={drugConfidence} />
                <ConfidenceNote confidence={drugConfidence} />
                <p>
                  Strongest lower-AUC association: <strong>{drugSummary?.strongestNegative || 'NA'}</strong> | Strongest
                  higher-AUC association: <strong>{drugSummary?.strongestPositive || 'NA'}</strong>
                </p>
              </div>
              <button
                type="button"
                className="ghost-button"
                onClick={() => downloadCorrelationBlock('gene_drug', 'drug_sensitivity.csv')}
                disabled={activeDownload === 'gene_drug'}
              >
                {activeDownload === 'gene_drug' ? 'Preparing CSV...' : 'Download full drug list'}
              </button>
            </div>
            <MirrorBarChart
              negative={correlation.result.gene_drug.top_negative}
              positive={correlation.result.gene_drug.top_positive}
              leftColor="#2f8f74"
              rightColor="#d86f3f"
              leftLabel="Lower AUC when expression is high"
              rightLabel="Higher AUC when expression is high"
            />
            <p className="annotation-note">{correlation.result.gene_drug.interpretation}</p>
            <div className="section-grid">
              <DataTable
                title="Lower AUC associations"
                rows={correlation.result.gene_drug.top_negative}
                columns={[
                  { key: 'name', label: 'Drug' },
                  { key: 'r', label: 'R', render: (row) => niceR(row.r) },
                  { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
                  { key: 'n', label: 'n', render: (row) => row.n ?? 'NA' },
                  { key: 'support_note', label: 'Support', render: (row) => <SupportNote row={row} /> },
                ]}
              />
              <DataTable
                title="Higher AUC associations"
                rows={correlation.result.gene_drug.top_positive}
                columns={[
                  { key: 'name', label: 'Drug' },
                  { key: 'r', label: 'R', render: (row) => niceR(row.r) },
                  { key: 'fdr', label: 'FDR', render: (row) => niceP(row.fdr) },
                  { key: 'n', label: 'n', render: (row) => row.n ?? 'NA' },
                  { key: 'support_note', label: 'Support', render: (row) => <SupportNote row={row} /> },
                ]}
              />
            </div>
          </section>

          {showExperimentalPanels ? (
            <>
              <section className="section-card section-card--experimental">
                <div className="section-card__header">
                  <div>
                    <p className="section-label">Experimental</p>
                    <h2>Survival Analysis</h2>
                    <ConfidenceBadge confidence={survivalConfidence} />
                    <ConfidenceNote confidence={survivalConfidence} />
                    <p>
                      {survival
                        ? `Log-rank p-value: ${niceP(survival.result.log_rank_p_value)}`
                        : correlation
                          ? 'Opt-in experimental panel. Run it explicitly for the current cohort when needed.'
                          : 'Run Analyze cohort first, then opt in to this panel if you need it.'}
                    </p>
                  </div>
                  <button
                    type="button"
                    className="ghost-button"
                    onClick={runSurvivalAnalysis}
                    disabled={loading || !correlation || runningSurvival}
                  >
                    {runningSurvival ? 'Running survival...' : survival ? 'Rerun survival panel' : 'Run survival panel'}
                  </button>
                </div>
                {sectionErrors.survival ? <div className="feedback feedback--error">{sectionErrors.survival}</div> : null}
                {survival?.warnings?.length ? (
                  <div className="feedback feedback--warning">
                    {survival.warnings.map((warning) => (
                      <p key={warning}>{warning}</p>
                    ))}
                  </div>
                ) : null}
                {survival ? (
                  <>
                    <LineChart curves={survival.result.curves} />
                    <div className="summary-grid summary-grid--tight">
                      <StatusRibbon label="Endpoint" value={survival?.method?.survival_endpoint || survivalEndpoint} />
                      <StatusRibbon label="Time unit" value="Months" />
                      <StatusRibbon label="Median threshold" value={niceR(survival.result.threshold)} />
                      <StatusRibbon label="High group" value={`n=${survival.result.high_group_n}, events=${survival.result.high_group_events}`} />
                      <StatusRibbon label="Low group" value={`n=${survival.result.low_group_n}, events=${survival.result.low_group_events}`} />
                      <StatusRibbon label="Total events" value={String(survival.result.event_count)} />
                      <StatusRibbon
                        label="Hazard ratio"
                        value={survival.result.hazard_ratio ? survival.result.hazard_ratio.toFixed(3) : 'NA'}
                      />
                      <StatusRibbon
                        label="HR 95% CI"
                        value={
                          survival.result.hazard_ratio_ci?.[0] !== null && survival.result.hazard_ratio_ci?.[1] !== null
                            ? `${niceR(survival.result.hazard_ratio_ci[0])} to ${niceR(survival.result.hazard_ratio_ci[1])}`
                            : 'NA'
                        }
                      />
                    </div>
                    <DataTable
                      title="Survival dataset provenance"
                      rows={survivalBreakdown}
                      columns={[
                        { key: 'dataset', label: 'Dataset' },
                        { key: 'sample_count', label: 'n' },
                        { key: 'event_count', label: 'Events' },
                        { key: 'group_counts', label: 'High/Low', render: (row) => formatCountMap(row.group_counts) },
                      ]}
                    />
                  </>
                ) : (
                  <p className="annotation-note">
                    {sectionErrors.survival
                      ? 'Survival results could not be generated for the current endpoint and cohort filters.'
                      : 'Survival panel has not been run for the current cohort yet.'}
                  </p>
                )}
              </section>

              <section className="section-card section-card--experimental">
                <div className="section-card__header">
                  <div>
                    <p className="section-label">Experimental</p>
                    <h2>Stage Association</h2>
                    <ConfidenceBadge confidence={stageConfidence} />
                    <ConfidenceNote confidence={stageConfidence} />
                    <p>
                      {stage
                        ? `${stage.method.hypothesis_test}: ${niceP(stage.result.p_value)}`
                        : correlation
                          ? 'Opt-in experimental panel. Run it explicitly for the current cohort when needed.'
                          : 'Run Analyze cohort first, then opt in to this panel if you need it.'}
                    </p>
                  </div>
                  <button
                    type="button"
                    className="ghost-button"
                    onClick={runStageAnalysis}
                    disabled={loading || !correlation || runningStage}
                  >
                    {runningStage ? 'Running stage...' : stage ? 'Rerun stage panel' : 'Run stage panel'}
                  </button>
                </div>
                {sectionErrors.stage ? <div className="feedback feedback--error">{sectionErrors.stage}</div> : null}
                {stage?.warnings?.length ? (
                  <div className="feedback feedback--warning">
                    {stage.warnings.map((warning) => (
                      <p key={warning}>{warning}</p>
                    ))}
                  </div>
                ) : null}
                {stage ? (
                  <>
                    <StageSummaryChart groups={stage.result.groups} />
                    <div className="section-grid">
                      <DataTable
                        title="Stage group summaries"
                        rows={stage.result.groups}
                        columns={[
                          { key: 'label', label: 'Group' },
                          { key: 'n', label: 'n' },
                          { key: 'median', label: 'Median', render: (row) => niceR(row.median) },
                          { key: 'q1', label: 'Q1', render: (row) => niceR(row.q1) },
                          { key: 'q3', label: 'Q3', render: (row) => niceR(row.q3) },
                        ]}
                      />
                      <DataTable
                        title="Stage dataset provenance"
                        rows={stageBreakdown}
                        columns={[
                          { key: 'dataset', label: 'Dataset' },
                          { key: 'sample_count', label: 'n' },
                          { key: 'group_counts', label: 'Group counts', render: (row) => formatCountMap(row.group_counts) },
                        ]}
                      />
                    </div>
                  </>
                ) : (
                  <p className="annotation-note">
                    {sectionErrors.stage
                      ? 'Stage results could not be generated for the selected feature and cohort filters.'
                      : 'Stage panel has not been run for the current cohort yet.'}
                  </p>
                )}
              </section>

              <section className="section-card section-card--experimental">
                <div className="section-card__header">
                  <div>
                    <p className="section-label">Experimental</p>
                    <h2>DGIdb Interaction Coverage</h2>
                    <p>
                      {druggability
                        ? `Genes with approved anti-neoplastic annotations: ${druggability.result.summary.genes_with_approved_antineoplastic_count}`
                        : 'Interaction coverage is summarized separately from correlation so failures are visible.'}
                    </p>
                  </div>
                </div>
                {sectionErrors.druggability ? <div className="feedback feedback--error">{sectionErrors.druggability}</div> : null}
                {druggability?.warnings?.length ? (
                  <div className="feedback feedback--warning">
                    {druggability.warnings.map((warning) => (
                      <p key={warning}>{warning}</p>
                    ))}
                  </div>
                ) : null}
                {druggability ? (
                  <div className="section-grid">
                    <DataTable
                      title="Gene-level interaction coverage"
                      rows={druggability.result.genes}
                      columns={[
                        { key: 'gene_symbol', label: 'Gene' },
                        { key: 'has_interaction', label: 'Any annotation', render: (row) => (row.has_interaction ? 'Yes' : 'No') },
                        { key: 'interaction_tier', label: 'Tier' },
                        { key: 'approved_antineoplastic_drug_count', label: 'Approved anti-neoplastic annotations' },
                        { key: 'drugs', label: 'Drugs', render: (row) => row.drugs.join(', ') || 'NA' },
                      ]}
                    />
                    <DataTable
                      title="Pathway-level interaction coverage"
                      rows={druggability.result.pathways}
                      columns={[
                        { key: 'pathway_name', label: 'Pathway' },
                        { key: 'has_interaction', label: 'Any annotation', render: (row) => (row.has_interaction ? 'Yes' : 'No') },
                        { key: 'interaction_tier', label: 'Tier' },
                        { key: 'approved_antineoplastic_drug_count', label: 'Approved anti-neoplastic annotations' },
                        { key: 'drugs', label: 'Drugs', render: (row) => row.drugs.join(', ') || 'NA' },
                      ]}
                    />
                  </div>
                ) : (
                  <p className="annotation-note">Interaction coverage could not be summarized for the current result set.</p>
                )}
              </section>
            </>
          ) : null}
        </>
      ) : (
        <section className="empty-state">
          <h2>Ready for cohort analysis</h2>
          <p>Choose a gene or signature, set cohort and mutation filters, and run the dashboard.</p>
        </section>
      )}
    </div>
  );
}

export default App;
