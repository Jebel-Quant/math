"""The introduction: a long-only constraint is a covariance shrinkage.

Jagannathan and Ma (2003).  Let x solve the fully invested, long-only
minimum-variance problem

    min x'Qx   s.t.  e'x = 1,  x >= 0.

The KKT conditions read Qx = gamma e + d with d >= 0 and d_i x_i = 0, so
with Qtilde = Q - (d e' + e d') one gets Qtilde x = Qx - d (e'x) - e (d'x)
= gamma e: x satisfies the first-order condition of the *unconstrained*
problem for Qtilde.  Every asset the constraint holds at zero has its
covariances with all others lowered by d_i -- the assets the estimate makes
look like good hedges are exactly those whose covariances are too high.

The experiment checks the identity numerically, and compares, in a rolling
backtest on the same market as Sin 2, the true risk of the minimum-variance
portfolio built from the sample covariance, from the sample covariance with
the long-only constraint, and from the Ledoit--Wolf shrunk covariance.
"""
from __future__ import annotations

import cvxpy as cp
import numpy as np

from conditioning import ledoit_wolf, sample_cov
from market import factor_model, returns


def gmv(q):
    y = np.linalg.solve(q, np.ones(len(q)))
    return y / y.sum()


def gmv_long_only(q):
    """Long-only minimum variance, its multipliers d and the matrix Qtilde."""
    n = len(q)
    x = cp.Variable(n)
    sign = x >= 0
    cp.Problem(cp.Minimize(cp.quad_form(x, cp.psd_wrap(q))),
               [cp.sum(x) == 1, sign]).solve(solver=cp.CLARABEL, tol_gap_abs=1e-14, tol_gap_rel=1e-12, tol_feas=1e-12)
    x, d = x.value, sign.dual_value / 2     # CVXPY's multiplier is for 2Qx
    e = np.ones(n)
    q_tilde = q - (np.outer(d, e) + np.outer(e, d))
    return x, d, q_tilde


def run(n=100, window=150, horizon=1000, step=25, seed=0):
    _, sigma = factor_model(n, seed=seed)
    r = returns(sigma, window + horizon, seed=seed + 2)
    best = np.sqrt(1.0 / (np.ones(n) @ np.linalg.solve(sigma, np.ones(n))))
    risk = {"sample": [], "long_only": [], "shrunk": []}
    turn = {k: [] for k in risk}
    prev = {}
    resid, binding, lam_min, cut = [], [], [], []
    for s in range(window, window + horizon, step):
        q = sample_cov(r[s - window:s])
        xl, d, qt = gmv_long_only(q)
        x = {"sample": gmv(q), "long_only": xl, "shrunk": gmv(ledoit_wolf(r[s - window:s])[0])}
        for k, v in x.items():
            risk[k].append(np.sqrt(v @ sigma @ v) / best)
            if k in prev:
                turn[k].append(np.abs(v - prev[k]).sum())
            prev[k] = v
        # The identity: Qtilde x is a multiple of e.
        g = qt @ xl
        resid.append(np.abs(g - g.mean()).max() / np.abs(q @ xl).max())
        typical = np.median(np.abs(q[np.triu_indices(n, 1)]))
        held = d > 1e-6 * typical             # the assets the constraint holds at zero
        binding.append(int(held.sum()))
        lam_min.append(np.linalg.eigvalsh(qt)[0] / np.linalg.eigvalsh(q)[0])
        # How much the constraint lowers the covariances of the assets it holds at zero.
        cut.append(float(np.median(d[held]) / typical) if held.any() else 0.0)
    return {
        "n": n, "window": window, "rebalances": len(resid),
        "excess_risk": {k: float(np.mean(v) - 1) for k, v in risk.items()},
        "turnover": {k: float(np.mean(v)) for k, v in turn.items()},
        "residual_max": float(np.max(resid)),
        "binding_median": float(np.median(binding)),
        "cut_median": float(np.median(cut)),
        "qtilde_min_eig_ratio": float(np.min(lam_min)),
    }
