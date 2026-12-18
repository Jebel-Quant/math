"""Sin 1: a covariance matrix estimated entry by entry is not a covariance.

Exponentially weighted averages are run for every entry, but the variances
use a short half-life and the covariances a long one -- a common choice,
since variances are believed to move faster.  Each entry is a reasonable
estimate; the matrix they form need not be positive semidefinite.
"""
from __future__ import annotations

import numpy as np

from market import factor_model, returns


def ewma_weights(t, halflife):
    w = 0.5 ** (np.arange(t)[::-1] / halflife)
    return w / w.sum()


def mixed_ewma(r, hl_var, hl_cov):
    """Variances with half-life hl_var, covariances with half-life hl_cov."""
    t = r.shape[0]
    cov_long = (r * ewma_weights(t, hl_cov)[:, None]).T @ r
    var_short = (r ** 2 * ewma_weights(t, hl_var)[:, None]).sum(axis=0)
    q = cov_long.copy()
    np.fill_diagonal(q, var_short)
    return q


def run(n=40, t=750, hl_var=10, hl_cov=120, seed=0):
    """Estimate at every date after a warm-up and report what goes wrong."""
    _, sigma = factor_model(n, seed=seed)
    r = returns(sigma, t, seed=seed + 1)
    warm = 250
    lam_min = []
    for s in range(warm, t + 1):
        lam_min.append(np.linalg.eigvalsh(mixed_ewma(r[:s], hl_var, hl_cov))[0])
    lam_min = np.array(lam_min)

    # The worst date: the eigenvector of the most negative eigenvalue claims
    # a negative variance; under the true covariance it is an ordinary
    # portfolio with a positive, sizeable risk.
    s = warm + int(np.argmin(lam_min))
    q = mixed_ewma(r[:s], hl_var, hl_cov)
    lam, vec = np.linalg.eigh(q)
    v = vec[:, 0]
    true_vol = float(np.sqrt(v @ sigma @ v))
    typical_vol = float(np.sqrt(np.median(np.diag(sigma))))
    return {
        "n": n,
        "dates": len(lam_min),
        "share_negative": float(np.mean(lam_min < 0)),
        "worst_lambda": float(lam[0]),
        "negative_count": int(np.sum(lam < 0)),
        "true_vol_of_v": true_vol,
        "typical_asset_vol": typical_vol,
        "hl_var": hl_var,
        "hl_cov": hl_cov,
        "lam_min_path": lam_min,
    }
