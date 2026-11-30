import assert from 'node:assert/strict';
import test from 'node:test';
import { readFileSync } from 'node:fs';
import { patientAnalysisScope, cellAnalysisScope, completedSubtype, REFERENCE_SCOPE } from '../src/analysisScope.js';

test('patient and cell scopes remain independent and use completed metadata', () => {
  const payload = { request: { datasets: ['TCGA'], subtype: 'LumA', ccle_subtype: 'Basal-like' },
    cohort_definition: { patient_sample_count: 499, ccle_sample_count: 19 } };
  assert.equal(patientAnalysisScope(payload), 'Analysis · TCGA · LumA · cohort n=499');
  assert.equal(cellAnalysisScope(payload), 'Analysis · CCLE · Basal-like (cell-line proxy) · context n=19');
  assert.equal(completedSubtype({ correlation: payload }), 'LumA');
  assert.equal(completedSubtype({ correlation: payload }, 'cell'), 'Basal-like');
});

test('gene sets, phenotype endpoints, All and zero samples are represented accurately', () => {
  assert.equal(patientAnalysisScope({ cohort_definition: { dataset: 'METABRIC', subtype: 'All', sample_count: 1904 } }), 'Analysis · METABRIC · All subtypes · cohort n=1,904');
  assert.equal(patientAnalysisScope({ request: { datasets: ['TCGA'], subtype: 'HER2' }, cohort_definition: { patient_sample_count: 0 } }), 'Analysis · TCGA · HER2 · cohort n=0');
  assert.match(cellAnalysisScope({ ccle_subtype: 'All', cell_line_count: 40 }), /All cell-line subtypes · context n=40/);
  assert.match(patientAnalysisScope(null), /unavailable/);
  assert.match(REFERENCE_SCOPE, /Not subtype-specific/);
});

test('overview highlights the completed subtype without filtering any comparison observations', () => {
  const source = readFileSync(new URL('../src/ExplorerApp.jsx', import.meta.url), 'utf8');
  assert.match(source, /Patient subtype for analysis/);
  assert.match(source, /Full-cohort overview · Search filters not applied/);
  assert.match(source, /selectedSubtype=\{selectedPatientSubtype\}/);
  assert.match(source, /selectedSubtype=\{selectedCellSubtype\}/);
  assert.match(source, /data-selected-subtype=\{group.subtype === selectedSubtype/);
  const chart = source.slice(source.indexOf('function ObservationBoxplot'), source.indexOf('function TargetExpressionOverview'));
  assert.doesNotMatch(chart, /filter\([^\n]*selectedSubtype/);
  const overview = source.slice(source.indexOf('function TargetExpressionOverview'), source.indexOf('function MultiGeneTargetSummary'));
  assert.doesNotMatch(overview, /state\./);
  const section = source.slice(source.indexOf('function SectionContent'), source.indexOf('function WorkspaceBlock('));
  assert.match(section, /<ScopeLabels scope=\{scope\} \/><\/div>[\s\S]*?<\/summary>/);
});
