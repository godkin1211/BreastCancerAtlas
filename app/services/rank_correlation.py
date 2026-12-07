"""Spearman correlations for sample-aligned feature and target matrices."""
import numpy as np
from scipy.stats import rankdata


def _mask_groups(finite):
    """Columns with identical observation masks can be ranked together."""
    groups = {}
    for col, packed in enumerate(np.packbits(finite, axis=0).T):
        groups.setdefault(packed.tobytes(), []).append(col)
    return [(finite[:, cols[0]], np.asarray(cols)) for cols in groups.values()]


def _centered_ranks(block):
    ranks = rankdata(block, method="average", axis=0)
    return ranks - ranks.mean(axis=0)


def pairwise_spearman(features, targets, *, min_pairs, chunk_size=512):
    """Return rho (NaN if undefined) and finite-pair counts. Rows must align."""
    if not features.index.equals(targets.index):
        raise ValueError("Spearman input sample indices must match")
    y = targets.to_numpy(dtype=np.float64, na_value=np.nan)
    target_groups = _mask_groups(np.isfinite(y))
    shape = (features.shape[1], targets.shape[1])
    rho = np.full(shape, np.nan)
    counts = np.zeros(shape, dtype=np.int32)
    for start in range(0, features.shape[1], chunk_size):
        x = features.iloc[:, start:start + chunk_size].to_numpy(dtype=np.float64, na_value=np.nan)
        for x_mask, cols in _mask_groups(np.isfinite(x)):
            for y_mask, queries in target_groups:
                valid = x_mask & y_mask
                cells = np.ix_(start + cols, queries)
                n = int(valid.sum())
                counts[cells] = n
                if n < min_pairs:
                    continue
                a = _centered_ranks(x[np.ix_(valid, cols)])
                b = _centered_ranks(y[np.ix_(valid, queries)])
                denom = np.linalg.norm(a, axis=0)[:, None] * np.linalg.norm(b, axis=0)
                with np.errstate(invalid="ignore", divide="ignore"):
                    rho[cells] = np.clip((a.T @ b) / denom, -1, 1)
    return rho, counts
