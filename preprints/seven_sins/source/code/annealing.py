"""Sin 5: simulated annealing against an interior-point solver.

The test problem is the fully invested, long-only version of the model
problem,

    max mu'x   s.t.  x'Qx <= sigma_max^2,  e'x = 1,  x >= 0,

a convex SOCP with a unique solution.  The conic solver is Clarabel via
CVXPY.  The annealer is the scheme a practitioner would write in an
afternoon: moves shift weight between two assets, so the budget and the
sign constraints hold exactly, the risk constraint enters as a penalty,
and the temperature is cooled geometrically.  The start and end
temperatures were picked from a 4 x 3 grid on this instance, which is more
help than it gets in production.  The penalty weight matters as much: a
tenth of the default lets the risk overshoot the budget, and run() reports
by how much.
"""
from __future__ import annotations

import time

import cvxpy as cp
import numpy as np

from market import factor_model


def instance(n=50, seed=0):
    mu, q = factor_model(n, seed=seed)
    # sigma_* of the fully invested minimum-variance portfolio (Sin 7) sets
    # the scale: a budget below it would make the problem infeasible.
    x = cp.Variable(n)
    cp.Problem(cp.Minimize(cp.quad_form(x, q)), [cp.sum(x) == 1, x >= 0]).solve(solver=cp.CLARABEL)
    sigma_star = float(np.sqrt(x.value @ q @ x.value))
    return mu, q, 1.25 * sigma_star


def solve_conic(mu, q, sigma_max):
    x = cp.Variable(len(mu))
    risk = cp.quad_form(x, cp.psd_wrap(q)) <= sigma_max ** 2
    prob = cp.Problem(cp.Maximize(mu @ x), [risk, cp.sum(x) == 1, x >= 0])
    prob.solve(solver=cp.CLARABEL)
    return x.value


def anneal(mu, q, sigma_max, iters, seed, t0=1e-5, t1=1e-9, penalty=1.0):
    rng = np.random.default_rng(seed)
    n = len(mu)
    x = np.full(n, 1.0 / n)
    qx = q @ x
    var = x @ qx
    f = lambda m, v: m - penalty * max(0.0, np.sqrt(v) - sigma_max)
    ret = mu @ x
    cur = f(ret, var)
    cool = (t1 / t0) ** (1.0 / iters)
    temp = t0
    for _ in range(iters):
        i, j = rng.integers(n, size=2)
        if i == j or x[j] == 0.0:
            temp *= cool
            continue
        d = rng.uniform(0.0, x[j])                    # move d from j to i
        dvar = d * d * (q[i, i] + q[j, j] - 2 * q[i, j]) + 2 * d * (qx[i] - qx[j])
        new = f(ret + d * (mu[i] - mu[j]), var + dvar)
        if new >= cur or rng.random() < np.exp((new - cur) / temp):
            x[i] += d
            x[j] -= d
            qx += d * (q[:, i] - q[:, j])
            var += dvar
            ret += d * (mu[i] - mu[j])
            cur = new
        temp *= cool
    return x


def run(n=50, runs=20, budgets=(20_000, 200_000), seed=0):
    mu, q, sigma_max = instance(n, seed)
    times = []
    for _ in range(runs):                 # one timing is noise; take the median
        t = time.perf_counter()
        xs = solve_conic(mu, q, sigma_max)
        times.append(time.perf_counter() - t)
    conic_time = float(np.median(times))
    best = mu @ xs
    out = {
        "n": n,
        "runs": runs,
        "sigma_max": sigma_max,
        "conic": {
            "time": conic_time,
            "violation": max(0.0, np.sqrt(xs @ q @ xs) / sigma_max - 1),
            "support": int(np.sum(xs > 1e-6)),
        },
    }
    for iters in budgets:
        t = time.perf_counter()
        sols = [anneal(mu, q, sigma_max, iters, seed=s) for s in range(runs)]
        elapsed = (time.perf_counter() - t) / runs
        gaps = [(best - mu @ x) / best for x in sols]
        viol = [max(0.0, np.sqrt(x @ q @ x) / sigma_max - 1) for x in sols]
        dist = [np.abs(a - b).sum() for k, a in enumerate(sols) for b in sols[k + 1:]]
        out[iters] = {
            "time": elapsed,
            "gap_median": float(np.median(gaps)),
            "gap_worst": float(np.max(gaps)),
            "violation_max": float(np.max(viol)),
            "dispersion": float(np.mean(dist)),
            "distance_to_opt": float(np.mean([np.abs(x - xs).sum() for x in sols])),
        }
    lax = [anneal(mu, q, sigma_max, budgets[0], seed=s, penalty=0.1) for s in range(runs)]
    out["lax_penalty"] = {
        "penalty": 0.1,
        "violation_max": float(max(np.sqrt(x @ q @ x) / sigma_max - 1 for x in lax)),
        "gap_median": float(np.median([(best - mu @ x) / best for x in lax])),
    }
    return out
