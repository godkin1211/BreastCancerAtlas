// Keep the contents mounted so closing a panel preserves its filters and pagination.
export function setResultPanelsOpen(root, open) {
  root?.querySelectorAll('details[data-result-panel]').forEach((panel) => {
    panel.open = open;
  });
}

export function revealEvidence(element) {
  if (!element) return;
  // An evidence anchor can itself be a panel or be nested several panels deep.
  for (let node = element; node; node = node.parentElement) {
    if (node.tagName === 'DETAILS') node.open = true;
  }
  // A module-level anchor should reveal its evidence, not just more closed headings.
  setResultPanelsOpen(element, true);
}
