"""Sin 2: ill-conditioning, seen in a rolling backtest.

The sample covariance of n assets over a window of T periods has a small
eigenvalue whenever T is not much larger than n.  The mean-variance
portfolio x* (equation anaSolution) weights the principal portfolios by
1/lambda_i, so it loads on exactly the directions the window knows least
about.  Two symptoms follow, and both are measured here against the true
covariance of the synthetic market:

* the risk the model predicts for x* is far below the risk it realises;
* x* swings from one rebalance to the next, which is turnover;
* its true Sharpe ratio falls short of the best attainable one.

Shrinkage towards a multiple of the identity (Ledoit--Wolf intensity) and
clipping the eigenvalues below the Marchenko--Pastur edge are compared
with the sample estimate.
"""
from __future__ import annotations

import numpy as np

from market import factor_model, returns


def sample_cov(r):
    rc = r - r.mean(axis=0)
    return rc.T @ rc / (r.shape[0] - 1)


def ledoit_wolf(r):
    """Shrink the sample covariance towards (tr S / n) I, Ledoit--Wolf 2004."""
    t, n = r.shape
    rc = r - r.mean(axis=0)
    s = rc.T @ rc / t
    m = np.trace(s) / n
    d2 = np.sum((s - m * np.eye(n)) ** 2)
    b2 = sum(np.sum((np.outer(x, x) - s) ** 2) for x in rc) / t ** 2
    kappa = min(b2, d2) / d2          # weight on the target
    return kappa * m * np.eye(n) + (1 - kappa) * s, kappa


def mp_clip(r):
    """Replace eigenvalues of the correlation matrix below the MP edge by their mean."""
    t, n = r.shape
    s = sample_cov(r)
    d = np.sqrt(np.diag(s))
    c = s / np.outer(d, d)
    lam, v = np.linalg.eigh(c)
    edge = (1 + np.sqrt(n / t)) ** 2
    noise = lam < edge
    if noise.any():
        lam = lam.copy()
        lam[noise] = lam[noise].mean()
    c = (v * lam) @ v.T
    return np.outer(d, d) * c


def mv_portfolio(mu, q, sigma_max):
    """Equation (anaSolution)."""
    y = np.linalg.solve(q, mu)
    return sigma_max * y / np.sqrt(mu @ y)


def run(n=100, window=150, horizon=1000, step=5, sigma_max=0.01, seed=0):
    mu, sigma = factor_model(n, seed=seed)
    r = returns(sigma, window + horizon, seed=seed + 2, mu=mu)
    out = {}
    estimators = {
        "sample": sample_cov,
        "shrunk": lambda x: ledoit_wolf(x)[0],
        "clipped": mp_clip,
    }
    for name, est in estimators.items():
        cond, pred, real, turn, eff = [], [], [], [], []
        best = np.sqrt(mu @ np.linalg.solve(sigma, mu))
        prev = None
        for s in range(window, window + horizon, step):
            # mu is known exactly: every error below is the covariance's
            q = est(r[s - window:s])
            x = mv_portfolio(mu, q, sigma_max)
            ev = np.linalg.eigvalsh(q)
            cond.append(ev[-1] / ev[0])
            pred.append(np.sqrt(x @ q @ x))
            real.append(np.sqrt(x @ sigma @ x))
            eff.append((mu @ x) / real[-1] / best)
            if prev is not None:
                turn.append(np.abs(x - prev).sum())
            prev = x
        out[name] = {
            "cond": float(np.median(cond)),
            "pred_vol": float(np.mean(pred)),
            "real_vol": float(np.mean(real)),
            "turnover": float(np.mean(turn)),
            "gross": float(np.abs(x).sum()),
            "efficiency": float(np.mean(eff)),
        }
    x_true = mv_portfolio(mu, sigma, sigma_max)
    out["true"] = {
        "cond": float(np.linalg.cond(sigma)),
        "gross": float(np.abs(x_true).sum()),
    }
    out["params"] = {"n": n, "window": window, "rebalances": len(cond), "step": step,
                     "kappa": float(ledoit_wolf(r[-window:])[1])}
    return out
