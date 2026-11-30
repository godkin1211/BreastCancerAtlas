import { useEffect, useId, useState } from 'react';
import InfoNotice from './InfoNotice.jsx';
import WarningNotice from './WarningNotice.jsx';
import { NETWORK_SOURCES, SOURCE_EVIDENCE_TYPES, sourceRoleDescription, sourceDirections, sourceNetworkRequest, layoutSourceNetwork, sourceNetworkFocus } from './sourceNetwork.js';
import './SourceInteractionNetwork.css';

export default function SourceInteractionNetwork({ targets, request, downloadText, encodeCsv }) {
  const [controls, setControls] = useState({ source: 'STRING', view: 'among', direction: 'both', sharedOnly: false, limit: 20 });
  const [result, setResult] = useState(null);
  const [error, setError] = useState('');
  const [focus, setFocus] = useState('');
  const [selection, setSelection] = useState(null);
  const [exporting, setExporting] = useState(false);
  const markerId = `source-arrow-${useId().replaceAll(':', '')}`;
  const requestKey = JSON.stringify(sourceNetworkRequest(targets, controls));
  useEffect(() => {
    let cancelled = false;
    request('/api/v1/analyze/source-network', JSON.parse(requestKey))
      .then(data => { if (!cancelled) { setResult({ key: requestKey, data }); setError(''); } })
      .catch(failure => { if (!cancelled) { setResult({ key: requestKey, data: null }); setError(failure.message || 'Network request failed.'); } });
    return () => { cancelled = true; };
  }, [requestKey, request]);
  const payload = result?.key === requestKey ? result.data : null;
  const loading = result?.key !== requestKey;
  const directions = sourceDirections(controls.source);
  const evidenceType = SOURCE_EVIDENCE_TYPES[controls.source];
  const update = patch => {
    setControls(current => ({ ...current, ...patch }));
    setFocus(''); setSelection(null); setError('');
  };
  const layout = layoutSourceNetwork(payload?.nodes || []);
  const positions = new Map(layout.nodes.map(n => [n.id, n]));
  const highlighted = sourceNetworkFocus(payload, focus);
  const selectedEdge = selection?.key === requestKey ? selection.edge : null;
  const focusedNode = positions.get(focus);
  const number = value => value == null ? '—' : Number(value).toLocaleString(undefined, { maximumSignificantDigits: 5 });
  const edgeDescription = edge => `${edge.source} (${edge.source_role}) ${edge.directed ? '→' : '—'} ${edge.target} (${edge.target_role}) · ${edge.evidence_source} · ${payload.metric}: ${number(['RNAInter', 'ENCORI', 'NPInter'].includes(controls.source) ? edge.evidence_count : edge.score)} · ${edge.detail || ''}`;
  async function exportFull() {
    setExporting(true);
    try {
      const full = await request('/api/v1/analyze/source-network', { ...JSON.parse(requestKey), include_full_results: true });
      if (!full.available) throw new Error(full.warnings?.join(' ') || 'Source unavailable');
      const stem = `network_${controls.source}_${controls.view}_${controls.direction}`;
      downloadText(`${stem}.json`, JSON.stringify(full, null, 2), 'application/json;charset=utf-8;');
      if (full.edges.length) downloadText(`${stem}_edges.csv`, encodeCsv(full.edges), 'text/csv;charset=utf-8;');
    } catch (failure) { setError(failure.message || 'Export failed.'); }
    finally { setExporting(false); }
  }
  return <div className="source-network" data-source={controls.source}>
    <div className="source-network__sources" role="group" aria-label="Interaction evidence source">
      {NETWORK_SOURCES.map(source => <button key={source} type="button" data-source={source} className={`toggle-button${controls.source === source ? ' toggle-button--active' : ''}`} aria-pressed={controls.source === source} onClick={() => update({ source, direction: sourceDirections(source)[0].value })}><span>{source}</span><small>{SOURCE_EVIDENCE_TYPES[source].shortLabel || SOURCE_EVIDENCE_TYPES[source].label}</small></button>)}
    </div>
    <div className="source-network__controls">
      <label>Network view<select aria-label="Network view" value={controls.view} onChange={e => update({ view: e.target.value })}>
        <option value="among">Among input targets</option><option value="partners">Input targets and their partners</option>
      </select></label>
      {controls.view === 'partners' ? <>
        <label>Relationship direction / input role<select aria-label="Partner direction" value={controls.direction} onChange={e => update({ direction: e.target.value })}>
          {directions.map(d => <option key={d.value} value={d.value}>{d.label}</option>)}
        </select></label>
        <label>Partner selection<select aria-label="Partner selection" value={controls.sharedOnly ? 'shared' : 'all'} onChange={e => update({ sharedOnly: e.target.value === 'shared' })}>
          <option value="all">All partners</option><option value="shared">Shared partners only (≥2 inputs)</option>
        </select></label>
        <label>Maximum external nodes<select aria-label="Maximum external nodes" value={controls.limit} onChange={e => update({ limit: Number(e.target.value) })}>{[10, 20, 50].map(n => <option key={n} value={n}>{n}</option>)}</select></label>
      </> : null}
    </div>
    <InfoNotice label="Source-specific network interpretation">{payload?.interpretation || 'Each network uses a single source. All requested input symbols are retained, including those without usable measured profiles. Source-wide evidence is not filtered by patient subtype.'}</InfoNotice>
    <InfoNotice label="Network display and ranking">{payload?.ranking} Inputs are dark circles; external partners are light circles. Teal external nodes connect to at least two distinct inputs. Click an input to highlight its partners; click a line to inspect its evidence. Only one-hop relationships are shown; shared partners do not establish a causal chain.</InfoNotice>
    {loading ? <div className="alert" role="status">Loading {controls.source} network…</div> : null}
    {error ? <div className="alert alert--error" role="alert">{error}</div> : null}
    {payload ? <>
      <WarningNotice label="Source network warnings">{payload.warnings?.join(' ')}</WarningNotice>
      <div className="source-network__stats">
        <span>Source: <strong>{payload.source}</strong></span><span>Inputs: <strong>{payload.query_genes.length}</strong></span>
        {controls.view === 'partners' ? <><span>All partners: <strong>{payload.available ? number(payload.total_partner_count) : 'Unavailable'}</strong></span><span>Matching filter: <strong>{payload.available ? number(payload.eligible_partner_count) : 'Unavailable'}</strong></span><span>Shown: <strong>{payload.shown_partner_count}</strong></span></> : null}
        <span>Edges shown: <strong>{payload.available ? payload.edges.length : 'Unavailable'}</strong></span>
      </div>
      {!payload.available ? <div className="alert" role="status">This source is unavailable. This is not a negative interaction result.</div> : !payload.edges.length ? <div className="alert">No matching evidence for this source and view. All inputs remain visible; absence of a record does not prove absence of interaction.</div> : null}
      <div className="source-network__legend">● Dark: input · ○ Gray: one-input partner · ● Teal: shared partner (≥2 inputs) · Partner size: number of matched inputs · Uniform line width</div>
      {payload.directed ? <p className="source-network__legend">Arrow: {controls.source === 'ChIP-Atlas' ? 'binding protein → gene with nearby binding evidence (not activation/repression)' : 'perturbed TF → responding gene (not direct binding)'}</p> : null}
      <div className="source-network__canvas">
        <div className="source-network__type" aria-label="Network relationship type">
          <strong>{payload.source} · {evidenceType.label}</strong>
          <span>{sourceRoleDescription(controls.source, controls.view, controls.direction)}</span>
        </div>
        <svg viewBox={`0 0 ${layout.width} ${layout.height}`} role="group" aria-label={`${payload.source} ${evidenceType.label} ${controls.view} interaction network`}>
          <defs><marker id={markerId} viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="#708694" /></marker></defs>
          {payload.edges.map((edge, index) => {
            const a = positions.get(edge.source), b = positions.get(edge.target);
            if (!a || !b) return null;
            const dx = b.x - a.x, dy = b.y - a.y, length = Math.hypot(dx, dy) || 1;
            const startX = a.x + dx / length * (a.size + 2), startY = a.y + dy / length * (a.size + 2);
            const endX = b.x - dx / length * (b.size + 4), endY = b.y - dy / length * (b.size + 4);
            const active = !focus || edge.source === focus || edge.target === focus;
            const choose = () => setSelection({ key: requestKey, edge });
            return <g key={`${edge.source}-${edge.target}-${index}`} opacity={active ? .85 : .08}>
              <line x1={startX} y1={startY} x2={endX} y2={endY} stroke="#708694" strokeWidth="1.8" markerEnd={edge.directed ? `url(#${markerId})` : undefined} />
              <line className="source-network__edge-hit" x1={startX} y1={startY} x2={endX} y2={endY} stroke="transparent" strokeWidth="10" role="button" tabIndex="0" aria-label={edgeDescription(edge)} onClick={choose} onKeyDown={e => { if (['Enter', ' '].includes(e.key)) { e.preventDefault(); choose(); } }}><title>{edgeDescription(edge)}</title></line>
            </g>;
          })}
          {layout.nodes.map(node => {
            const choose = () => { setFocus(current => current === node.id ? '' : node.id); setSelection(null); };
            return <g key={node.id} data-gene={node.id} data-input={node.is_input} opacity={!highlighted || highlighted.has(node.id) ? 1 : .18} className="source-network__node" role="button" tabIndex="0" aria-pressed={focus === node.id} aria-label={`${node.id}${node.is_input ? ', input' : `, partner of ${node.matched_query_count} inputs`}`} onClick={choose} onKeyDown={e => { if (['Enter', ' '].includes(e.key)) { e.preventDefault(); choose(); } }}>
              <circle cx={node.x} cy={node.y} r={node.size} fill={node.is_input ? '#1d6173' : node.matched_query_count >= 2 ? '#bde2df' : '#e3e9ef'} stroke={focus === node.id ? '#cc743a' : '#6a929d'} strokeWidth={focus === node.id ? 3 : 1.5} />
              <text x={node.x} y={node.y + node.size + 15} textAnchor="middle" fontSize={layout.nodes.length > 45 ? 10 : 12} fill="#263845">{node.id}</text>
              <title>{node.id} · {node.is_input ? 'Requested input' : `Matched inputs: ${node.matched_queries.join(', ')}`} · {node.degree} displayed neighbor(s)</title>
            </g>;
          })}
        </svg>
      </div>
      {focusedNode ? <div className="alert">{focusedNode.id}: {focusedNode.is_input ? `${focusedNode.degree} displayed partner(s)` : `Matched inputs: ${focusedNode.matched_queries.join(', ')}`} <button type="button" className="secondary-button" onClick={() => setFocus('')}>Clear highlight</button></div> : null}
      {selectedEdge ? <div className="alert" role="status">{edgeDescription(selectedEdge)}<button type="button" className="secondary-button" onClick={() => setSelection(null)}>Close details</button></div> : null}
      <button type="button" className="secondary-button" disabled={!payload.available || exporting} onClick={exportFull}>{exporting ? 'Exporting…' : 'Export full matching network (JSON + CSV)'}</button>
      <details className="source-network__details"><summary>Displayed partners and evidence</summary>
        {payload.partners.length ? <div className="table-wrap"><table><thead><tr><th>Partner</th><th>Matched input count</th><th>Matched inputs</th></tr></thead><tbody>{payload.partners.map(n => <tr key={n.id}><td>{n.id}</td><td>{n.matched_query_count}</td><td>{n.matched_queries.join(', ')}</td></tr>)}</tbody></table></div> : null}
        <div className="table-wrap"><table><thead><tr><th>Source endpoint</th><th>Target endpoint</th><th>{payload.metric}</th><th>Annotation</th></tr></thead><tbody>{payload.edges.map((edge, i) => <tr key={i}><td>{edge.source} ({edge.source_role})</td><td>{edge.target} ({edge.target_role})</td><td>{number(['RNAInter', 'ENCORI', 'NPInter'].includes(controls.source) ? edge.evidence_count : edge.score)}</td><td>{edge.detail || '—'}</td></tr>)}</tbody></table></div>
      </details>
    </> : null}
  </div>;
}
