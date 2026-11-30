import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

const read = (file) => readFileSync(new URL(`../src/${file}`, import.meta.url), 'utf8');

test('warnings are initially hidden and use an accessible explicit click trigger', () => {
  const source = read('WarningNotice.jsx');
  assert.match(source, /useState\(false\)/);
  assert.match(source, /aria-expanded=\{open\} aria-controls=\{id\}/);
  assert.match(source, /hidden=\{!open\}/);
  assert.match(source, /aria-label=\{label\}/);
  assert.match(source, /<circle cx="12" cy="12" r="9"/);
  assert.doesNotMatch(source, /onMouseEnter|onMouseOver/);
});

test('warnings support Escape, outside clicks, explicit close and listener cleanup', () => {
  const source = read('WarningNotice.jsx');
  assert.match(source, /event.key !== 'Escape'/);
  assert.match(source, /contains\(event.target\)/);
  assert.match(source, /'Close information' : 'Close warnings'/);
  assert.match(source, /trigger.current\?\.focus\(\)/);
  assert.match(source, /removeEventListener\('pointerdown', dismissOutside\)/);
  assert.match(source, /removeEventListener\('keydown', dismissEscape, true\)/);
});

test('search warning banners are replaced without hiding fatal errors or loading notices', () => {
  const source = read('ExplorerApp.jsx');
  // The single remaining legacy yellow banner belongs to Browse, not search results.
  assert.equal((source.match(/className="alert alert--warning"/g) || []).length, 1);
  assert.match(source, /className="alert alert--error"/);
  assert.match(read('ResultSummary.jsx'), /role="status"/);
  assert.match(read('ResultSummary.jsx'), /<WarningNotice label="Evidence limitations">/);
  assert.match(read('WarningNotice.css'), /\.warning-notice__panel\[hidden\]\s*\{\s*display: none;/);
});

test('warnings are owned by their analysis blocks rather than the results root', () => {
  const source = read('ExplorerApp.jsx');
  const singleRoot = source.slice(source.indexOf('<CohortSummary result={activeResult} />'));
  assert.doesNotMatch(singleRoot, /<WarningNotice/);
  const multiRoot = source.slice(source.indexOf('function GeneSetWorkspace'), source.indexOf('function InputTargetEvidence'));
  assert.ok(multiRoot.indexOf('<Section title="Resolved Molecular Set"') < multiRoot.indexOf('<WarningNotice'));
  const correlation = source.slice(source.indexOf('function CorrelationWorkspace'), source.indexOf('function fdrMagnitude'));
  assert.match(correlation, /<WarningNotice label="Correlation analysis warnings">/);
  const interactionStart = source.indexOf('function InteractionWorkspace');
  const interaction = source.slice(interactionStart, source.indexOf('\nfunction ', interactionStart + 1));
  assert.match(interaction, /<WarningNotice label="Relationship evidence warnings">/);
  const summary = read('ResultSummary.jsx');
  assert.ok(summary.indexOf('<details className="result-summary__scope">') < summary.indexOf('<WarningNotice'));
});
