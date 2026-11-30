// Use completed response metadata, never the sidebar's unsent draft selections.
export function patientAnalysisScope(payload) {
  if (!payload) return 'Analysis · Patient context unavailable';
  const cohort = payload.cohort_definition || {};
  const request = payload.request || {};
  const datasets = cohort.contributing_patient_datasets || cohort.requested_patient_datasets || request.datasets || (cohort.dataset ? [cohort.dataset] : []);
  const subtype = cohort.patient_subtype ?? cohort.subtype ?? request.subtype ?? 'Context unavailable';
  const n = cohort.patient_sample_count ?? cohort.sample_count;
  return ['Analysis', datasets.join(' + ') || 'Patient dataset', subtype === 'All' ? 'All subtypes' : subtype,
    ...(n != null ? [`cohort n=${Number(n).toLocaleString('en-US')}`] : [])].join(' · ');
}

export function cellAnalysisScope(payload) {
  if (!payload) return 'Analysis · CCLE context unavailable';
  const cohort = payload.cohort_definition || {};
  const subtype = cohort.ccle_subtype ?? payload.request?.ccle_subtype ?? payload.ccle_subtype ?? 'Context unavailable';
  const n = cohort.ccle_sample_count ?? payload.cell_line_count;
  return ['Analysis', 'CCLE', subtype === 'All' ? 'All cell-line subtypes' : `${subtype} (cell-line proxy)`,
    ...(n != null ? [`context n=${Number(n).toLocaleString('en-US')}`] : [])].join(' · ');
}

export function completedSubtype(result, domain = 'patient') {
  const payload = result?.correlation || result?.geneSet;
  const cohort = payload?.cohort_definition || {};
  return domain === 'cell'
    ? cohort.ccle_subtype ?? payload?.request?.ccle_subtype ?? 'All'
    : cohort.patient_subtype ?? cohort.subtype ?? payload?.request?.subtype ?? 'All';
}

export const REFERENCE_SCOPE = 'Reference evidence · Not subtype-specific';
