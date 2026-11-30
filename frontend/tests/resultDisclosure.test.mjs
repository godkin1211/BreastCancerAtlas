import assert from 'node:assert/strict';
import test from 'node:test';
import { readFileSync } from 'node:fs';
import { revealEvidence, setResultPanelsOpen } from '../src/resultDisclosure.js';

function node(tagName, parentElement = null, panels = []) {
  return { tagName, parentElement, open: false, querySelectorAll(selector) {
    assert.equal(selector, 'details[data-result-panel]');
    return panels;
  } };
}

test('expand/collapse all changes only report panels within the given result', () => {
  const panels = [node('DETAILS'), node('DETAILS')];
  const root = node('DIV', null, panels);
  setResultPanelsOpen(root, true);
  assert.ok(panels.every((panel) => panel.open));
  setResultPanelsOpen(root, false);
  assert.ok(panels.every((panel) => !panel.open));
  setResultPanelsOpen(null, false);
});

test('evidence navigation reveals the target and every enclosing disclosure', () => {
  const outer = node('DETAILS');
  const inner = node('DETAILS', node('DIV', outer));
  const target = node('DIV', inner);
  revealEvidence(target);
  assert.equal(outer.open, true);
  assert.equal(inner.open, true);
  assert.equal(target.open, false);
  revealEvidence(null);
});

test('module-level links reveal child panels without expanding unrelated panels', () => {
  const child = node('DETAILS');
  const unrelated = node('DETAILS');
  const target = node('DETAILS', null, [child]);
  revealEvidence(target);
  assert.equal(target.open, true);
  assert.equal(child.open, true);
  assert.equal(unrelated.open, false);
});

test('both search workspaces use disclosures, while Guide and Browse remain outside the provider', () => {
  const source = readFileSync(new URL('../src/ExplorerApp.jsx', import.meta.url), 'utf8');
  assert.equal((source.match(/<ResultDisclosureTools \/>/g) || []).length, 2);
  assert.match(source, /createContext\(false\)/);
  assert.match(source, /Provider key=\{`\$\{activePage\}-\$\{resultRevision\}`\} value=\{true\}/);
  assert.match(source, /setResultRevision\(\(revision\) => revision \+ 1\)/);
  assert.equal((source.match(/data-result-panel>/g) || []).length, 2);
  assert.doesNotMatch(source, /<details[^>]*\bopen[= >]/);
});
