from __future__ import annotations

import numpy as np
import pandas as pd


def single_signature_ssgsea(
    matrix: pd.DataFrame,
    gene_set: list[str],
    alpha: float = 0.25,
) -> pd.Series:
    normalized_genes = {gene.strip().upper() for gene in gene_set if gene.strip()}
    if not normalized_genes:
        raise ValueError("Empty gene signature")

    columns = np.array([str(col).upper() for col in matrix.columns], dtype=object)
    hits = np.isin(columns, list(normalized_genes))
    hit_count = int(hits.sum())
    if hit_count == 0:
        raise ValueError("None of the requested signature genes are present")
    if hit_count == 1:
        gene_name = matrix.columns[np.flatnonzero(hits)[0]]
        return pd.to_numeric(matrix[gene_name], errors="coerce")

    values = matrix.to_numpy(dtype=np.float32, copy=False)
    n_samples, n_genes = values.shape
    miss_count = max(n_genes - hit_count, 1)
    miss_penalty = 1.0 / miss_count
    scores = np.zeros(n_samples, dtype=np.float32)

    for row_index in range(n_samples):
        row = values[row_index]
        order = np.argsort(-row, kind="mergesort")
        ordered_hits = hits[order]
        weighted_hits = np.where(
            ordered_hits,
            np.power(np.abs(row[order]) + 1e-9, alpha, dtype=np.float32),
            0.0,
        )
        hit_norm = float(weighted_hits.sum())
        if hit_norm <= 0:
            scores[row_index] = np.nan
            continue
        running = np.cumsum(
            np.where(ordered_hits, weighted_hits / hit_norm, -miss_penalty)
        )
        scores[row_index] = running.sum() / n_genes

    return pd.Series(scores, index=matrix.index, name="ssgsea_score")
