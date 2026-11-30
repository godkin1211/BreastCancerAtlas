import { buildResultSummary } from './resultSummary.js';
import './ResultSummary.css';
import WarningNotice from './WarningNotice.jsx';
import InfoNotice from './InfoNotice.jsx';
import { InfoHeading, InfoScope } from './InformationLayout.jsx';

const STATUS_LABELS = {
  supported: 'Statistical support', exploratory: 'Exploratory', annotated: 'Database annotation',
  mixed: 'Conflicting directions', no_support: 'Criteria not met', unavailable: 'Unavailable', failed: 'Analysis failed',
  binding: 'Binding evidence', insufficient_inputs: 'Insufficient query TFs',
};

function FindingCard({ item, onNavigate }) {
  return (
    <InfoScope><article className={`summary-finding summary-finding--${item.status}`} data-summary-finding={item.id}>
      <div className="summary-finding__top">
        <InfoHeading><h3>{item.title}</h3></InfoHeading>
        <span className="summary-status">{STATUS_LABELS[item.status]}</span>
      </div>
      <p className="summary-finding__meaning">{item.text}</p>
      {item.evidence[0] ? <p className="summary-finding__metric">{item.evidence[0]}</p> : null}
      <p className="summary-finding__source">{item.source}</p>
      <InfoNotice label="Interpretation and limitations">
        <ul>{item.evidence.slice(1).map((text) => <li key={text}>{text}</li>)}</ul>
      </InfoNotice>
      <button type="button" className="summary-evidence-link" onClick={() => onNavigate(item.id)}>
        View evidence <span aria-hidden="true">→</span>
      </button>
    </article></InfoScope>
  );
}

export default function ResultSummary({ result, filters, onNavigate, loading = false }) {
  const summary = buildResultSummary(result, filters);
  if (!summary) return null;
  const context = summary.context;
  return (
    <section className="result-summary" aria-labelledby="result-summary-title">
      <header className="result-summary__header">
        <div>
          <span className="eyebrow">Key findings from this search</span>
          <h2 id="result-summary-title">Result Summary</h2>
        </div>
        <span className="result-summary__count">{context.inputs.length}/{context.requested.length} targets analyzed</span>
      </header>
      <div className="result-summary__context">
        <span>{context.inputs.slice(0, 5).join(' · ')}{context.inputs.length > 5 ? ` · +${context.inputs.length - 5} more` : ''}</span>
        <span>{context.patient} · n={context.sampleCount ?? 'NA'} · {context.modality}</span>
      </div>
      <p className="result-summary__headline">{summary.headline}</p>
      {loading ? <p className="result-summary__notice" role="status">Analysis in progress. This summary still describes the last completed result.</p> : null}
      <div className="result-summary__findings">
        {summary.highlights.map((item) => <FindingCard key={item.id} item={item} onNavigate={onNavigate} />)}
      </div>
      {summary.sharedTFFindings.length ? (
        <InfoScope><section className="result-summary__shared-tf" aria-labelledby="summary-shared-tf-title">
          <InfoHeading><h3 id="summary-shared-tf-title">Shared TF binding</h3></InfoHeading>
          <InfoNotice label="Shared TF binding context">Source-wide evidence across all requested queries, independent of patient filters. Binding does not prove functional regulation.</InfoNotice>
          <div className="result-summary__findings">
            {summary.sharedTFFindings.map((item) => <FindingCard key={item.id} item={item} onNavigate={onNavigate} />)}
          </div>
        </section></InfoScope>
      ) : null}
      {summary.additionalFindings.length ? (
        <details className="result-summary__additional">
          <summary>More findings ({summary.additionalFindings.length})</summary>
          <div className="result-summary__findings">
            {summary.additionalFindings.map((item) => <FindingCard key={item.id} item={item} onNavigate={onNavigate} />)}
          </div>
        </details>
      ) : null}
      {summary.unavailable.length ? (
        <div className="result-summary__coverage" aria-label="Evidence without a highlighted finding">
          {summary.unavailable.map((item) => (
            <div key={item.id}>
              <strong>{item.title}</strong><span className="summary-status">{STATUS_LABELS[item.status]}</span>
              <p>{item.text}</p>
              {item.evidence.length ? <small>{item.evidence.join(' ')}</small> : null}
            </div>
          ))}
        </div>
      ) : null}
      <details className="result-summary__scope">
        <summary>Analysis scope and limitations{summary.warnings.length ? ` (${summary.warnings.length} notices)` : ''}</summary>
        {summary.warnings.length ? (
          <WarningNotice label="Evidence limitations">
            <p>Some evidence is missing or limited. Review the analysis scope before interpreting the findings.</p>
            {summary.warnings.map((text, index) => <p key={`${index}-${text}`}>{text}</p>)}
          </WarningNotice>
        ) : null}
        <dl>
          <div><dt>Analyzed inputs</dt><dd>{context.inputs.join(', ')}</dd></div>
          {context.sharedTFQueries.length ? <div><dt>TF lookup inputs</dt><dd>{context.sharedTFQueries.join(', ')} (all requested symbols; source-wide)</dd></div> : null}
          <div><dt>TP53 filters</dt><dd>{context.mutationFilters}</dd></div>
          <div><dt>Stage filters</dt><dd>{context.stageFilters}</dd></div>
          <div><dt>CCLE subtype</dt><dd>{context.ccle}; each drug finding reports its cell-line evidence separately.</dd></div>
          {context.displayFdr ? <div><dt>Display filters</dt><dd>FDR: {context.displayFdr}; support: {context.displaySupport}. Summary criteria can be stricter than display filters.</dd></div> : null}
        </dl>
        <p>{summary.method}</p>
      </details>
    </section>
  );
}
