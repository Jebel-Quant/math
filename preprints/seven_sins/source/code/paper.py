# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "numpy>=2.0",
#     "scipy>=1.13",
#     "cvxpy>=1.6",
#     "clarabel>=0.9",
#     "matplotlib>=3.9",
# ]
# ///
"""Compute every number, table and figure the paper quotes.

Run from source/ as `uv run code/paper.py`.  Writes tables/numbers.tex
(one macro per quoted number), tables/*.tex and figs/*.pdf.  Nothing in
sins.tex beyond the 2013 figure volCon1.pdf is typed in by hand.

Everything is seeded, so all output is reproducible except the solver
timings in tables/annealing.tex, which depend on the machine.
"""
from __future__ import annotations

import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import matplotlib  # noqa: E402

matplotlib.use("pdf")
import matplotlib.pyplot as plt  # noqa: E402

import annealing  # noqa: E402
import conditioning  # noqa: E402
import longonly  # noqa: E402
import negative  # noqa: E402

ROOT = HERE.parent
TABLES = ROOT / "tables"
FIGS = ROOT / "figs"

macros: dict[str, str] = {}


def pct(x, digits=0):
    return f"{100 * x:.{digits}f}\\%"


def sci(x, digits=1):
    m, e = f"{x:.{digits}e}".split("e")
    return f"{m}\\times 10^{{{int(e)}}}"


def table(name, header, rows, align):
    lines = [f"\\begin{{tabular}}{{{align}}}", "\\hline", " & ".join(header) + " \\\\", "\\hline"]
    lines += [" & ".join(r) + " \\\\" for r in rows]
    lines += ["\\hline", "\\end{tabular}"]
    (TABLES / f"{name}.tex").write_text("\n".join(lines) + "\n")


def sin1():
    pairs = [(20, 60), (10, 120), (5, 250)]
    sizes = [20, 40, 80]
    rows = []
    main = None
    for hv, hc in pairs:
        cells = [f"{hv}", f"{hc}"]
        for n in sizes:
            d = negative.run(n=n, hl_var=hv, hl_cov=hc)
            cells.append(pct(d["share_negative"]))
            if (hv, hc, n) == (10, 120, 40):
                main = d
        rows.append(cells)
    table("negative", ["$h_{\\mathrm{var}}$", "$h_{\\mathrm{cov}}$", *[f"$n={n}$" for n in sizes]],
          rows, "rr|rrr")
    m = main
    macros.update({
        "SinOneN": str(m["n"]),
        "SinOneDates": str(m["dates"]),
        "SinOneHlVar": str(m["hl_var"]),
        "SinOneHlCov": str(m["hl_cov"]),
        "SinOneShare": pct(m["share_negative"]),
        "SinOneLambda": sci(m["worst_lambda"]),
        "SinOneNegCount": str(m["negative_count"]),
        "SinOneTrueVol": pct(m["true_vol_of_v"], 2),
        "SinOneAssetVol": pct(m["typical_asset_vol"], 2),
    })
    fig, ax = plt.subplots(figsize=(6, 2.6))
    ax.plot(m["lam_min_path"] * 1e4, lw=0.9, color="0.2")
    ax.axhline(0, color="tab:red", lw=0.8)
    ax.set_xlabel("estimation date")
    ax.set_ylabel(r"$\lambda_{\min}(Q)\ \times 10^{4}$")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGS / "lambda_min.pdf")
    plt.close(fig)


def sin2():
    d = conditioning.run()
    names = {"sample": "sample", "shrunk": "Ledoit--Wolf", "clipped": "Marchenko--Pastur clipped"}
    rows = [[names[k], f"{d[k]['cond']:.0f}", f"{d[k]['real_vol'] / 0.01:.2f}",
             f"{d[k]['turnover']:.2f}", f"{d[k]['gross']:.1f}", pct(d[k]["efficiency"])] for k in names]
    rows.append(["true $\\Sigma$", f"{d['true']['cond']:.0f}", "1.00", "--", f"{d['true']['gross']:.1f}", "100\\%"])
    table("conditioning", ["covariance", "$\\lambda_1/\\lambda_n$", "realised/budget",
                           "turnover", "gross", "Sharpe"], rows, "l|rrrrr")
    p = d["params"]
    macros.update({
        "SinTwoN": str(p["n"]), "SinTwoWindow": str(p["window"]),
        "SinTwoRebalances": str(p["rebalances"]), "SinTwoStep": str(p["step"]),
        "SinTwoRealised": f"{d['sample']['real_vol'] / 0.01:.1f}",
        "SinTwoTurnover": f"{d['sample']['turnover']:.1f}",
        "SinTwoTurnoverClipped": f"{d['clipped']['turnover']:.2f}",
        "SinTwoEfficiency": pct(d["sample"]["efficiency"]),
        "SinTwoKappa": f"{p['kappa']:.2f}",
    })


def sin5():
    d = annealing.run()
    rows = [["interior point (Clarabel)", f"{1000 * d['conic']['time']:.0f}", "0", "0", "0"]]
    for it in (20_000, 200_000):
        a = d[it]
        rows.append([f"annealing, {it:_} steps".replace("_", "\\,"), f"{1000 * a['time']:.0f}",
                     pct(a["gap_median"], 1), pct(a["gap_worst"], 1), f"{a['dispersion']:.2f}"])
    table("annealing", ["method", "ms", "median gap", "worst gap", "spread"], rows, "l|rrrr")
    a = d[200_000]
    # A ratio of timings: keep one significant digit and no more.
    ratio = a["time"] / d["conic"]["time"]
    speedup = f"{float(f'{ratio:.1g}'):.0f}"
    macros.update({
        "SinFiveN": str(d["n"]), "SinFiveRuns": str(d["runs"]),
        "SinFiveSupport": str(d["conic"]["support"]),
        "SinFiveGap": pct(a["gap_median"], 1),
        "SinFiveSpread": f"{a['dispersion']:.2f}",
        "SinFiveSpeedup": speedup,
        "SinFiveLaxPenalty": f"{d['lax_penalty']['penalty']:g}",
        "SinFiveLaxViolation": pct(d["lax_penalty"]["violation_max"]),
    })


def intro():
    d = longonly.run()
    names = {"sample": "sample, unconstrained", "long_only": "sample, long-only", "shrunk": "Ledoit--Wolf, unconstrained"}
    rows = [[names[k], pct(d["excess_risk"][k]), f"{d['turnover'][k]:.2f}"] for k in names]
    table("longonly", ["minimum-variance portfolio", "excess risk", "turnover"], rows, "l|rr")
    macros.update({
        "JMN": str(d["n"]), "JMWindow": str(d["window"]), "JMRebalances": str(d["rebalances"]),
        "JMResidual": sci(d["residual_max"]),
        "JMBinding": f"{d['binding_median']:.0f}",
        "JMCut": pct(d["cut_median"]),
        "JMExcessSample": pct(d["excess_risk"]["sample"]),
        "JMExcessLong": pct(d["excess_risk"]["long_only"]),
        "JMExcessShrunk": pct(d["excess_risk"]["shrunk"]),
        "JMEigRatio": f"{d['qtilde_min_eig_ratio']:.3f}",
    })


def main():
    TABLES.mkdir(exist_ok=True)
    FIGS.mkdir(exist_ok=True)
    for step in (sin1, sin2, sin5, intro):
        print(f"==> {step.__name__}", flush=True)
        step()
    body = "\n".join(f"\\newcommand{{\\{k}}}{{\\ensuremath{{{v}}}}}" if "times" in v
                     else f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in sorted(macros.items()))
    (TABLES / "numbers.tex").write_text("% Written by code/paper.py -- do not edit.\n" + body + "\n")


if __name__ == "__main__":
    main()
