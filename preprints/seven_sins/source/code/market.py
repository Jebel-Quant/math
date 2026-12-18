"""A synthetic market with a known covariance, shared by all experiments.

Every experiment in the paper needs a "true" covariance against which an
estimate can be judged, so returns are drawn from a factor model whose
covariance is known exactly: k factors with decaying variances, loadings
around one for the first (market) factor and around zero for the rest, and
idiosyncratic noise of varying size.  Daily scale: volatilities of order 1-2%.
"""
from __future__ import annotations

import numpy as np


def factor_model(n, k=3, seed=0):
    """Return (mu, sigma) for an n-asset, k-factor market.

    Expected returns are proportional to the market loading plus a small
    asset-specific term, so the market portfolio is not exactly optimal.
    """
    rng = np.random.default_rng(seed)
    loadings = rng.normal(0.0, 0.5, size=(n, k))
    loadings[:, 0] += 1.0
    fvar = (0.010 ** 2) * np.array([1.0, 0.4, 0.2, 0.1, 0.05][:k])
    idio = (rng.uniform(0.008, 0.020, size=n)) ** 2
    sigma = loadings @ np.diag(fvar) @ loadings.T + np.diag(idio)
    mu = 0.0003 * loadings[:, 0] + 0.0002 * rng.normal(size=n)
    return mu, sigma


def returns(sigma, t, seed=1, mu=None):
    """t Gaussian return vectors with covariance sigma (rows are periods)."""
    rng = np.random.default_rng(seed)
    n = sigma.shape[0]
    chol = np.linalg.cholesky(sigma)
    r = rng.normal(size=(t, n)) @ chol.T
    return r if mu is None else r + mu
