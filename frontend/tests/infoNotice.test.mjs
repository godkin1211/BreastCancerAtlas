import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

const read = (file) => readFileSync(new URL(`../src/${file}`, import.meta.url), 'utf8');

test('information reuses click-only, accessible, dismissible notice behavior with a distinct icon', () => {
  assert.match(read('InfoNotice.jsx'), /<WarningNotice tone="info" label=\{label\}/);
  const shared = read('WarningNotice.jsx');
  assert.match(shared, /useState\(false\)/);
  assert.match(shared, /aria-expanded=\{open\} aria-controls=\{id\}/);
  assert.match(shared, /<circle cx="12" cy="7"/);
  assert.match(shared, /d="M12 11v6"/);
  assert.match(shared, /'Close information'/);
  assert.match(read('WarningNotice.css'), /\.warning-notice--info/);
});

test('search input guidance and result explanations use information notices without hiding results', () => {
  const source = read('ExplorerApp.jsx');
  const sidebar = source.slice(source.indexOf('function QueryPanel'), source.indexOf('function AnalysisControls'));
  assert.ok((sidebar.match(/<InfoNotice/g) || []).length >= 5);
  assert.match(sidebar, /role="status"/);
  assert.match(sidebar, /<label htmlFor="query-survival-endpoint">/);
  assert.match(source, /<p className="scatter-view-note">Not found in this matrix:/);
  assert.match(source, /<span className="plot-caption">\s*\{niceCount\(flat.length\)\}/);
  assert.match(source, /<InfoNotice label="Stage heatmap scoring">/);
  assert.match(read('SourceInteractionNetwork.jsx'), /No matching evidence for this source and view/);
  assert.match(read('ResultSummary.jsx'), /<InfoNotice label="Interpretation and limitations">/);
});

test('information icons render in their nearest heading without moving form labels or warnings', () => {
  assert.match(read('InfoNotice.jsx'), /createPortal\(notice, scope.host\)/);
  const layout = read('InformationLayout.jsx');
  assert.match(layout, /className="information-slot"/);
  assert.match(layout, /<InfoHeading key=\{child.key\}>\{child\}<\/InfoHeading>/);
  assert.match(read('WarningNotice.jsx'), /event.target.closest\('summary'\)/);
  assert.match(read('WarningNotice.css'), /\.result-disclosure:not\(\[open\]\) > summary \.information-slot/);
  const source = read('ExplorerApp.jsx');
  assert.match(source, /<InfoHeading><h2>\{title\}<\/h2><\/InfoHeading>/);
  assert.match(source, /<span className="field-note" role="status">Loading stage counts/);
});
