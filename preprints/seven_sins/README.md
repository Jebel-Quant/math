# Seven Sins in Portfolio Optimization

Thomas Schmelzer and Raphael Hauser. First posted in 2013 as
[arXiv:1310.3396](https://arxiv.org/abs/1310.3396); this is the v2 revision.

The paper is for practitioners. It lists seven common mistakes in setting up
mean-variance portfolio models and solving them: negative eigenvalues in the
covariance matrix, ignoring ill-conditioning, the two-stage "intermediate
step", missing convexity, the wrong solver, ignoring liftings, and
infeasible problems.

## What changed since 2013

- **The introduction no longer calls allocation targets artificial.** The
  2013 text said they were unnecessary once estimation and numerics are done
  carefully. Following Jagannathan and Ma (2003), v2 shows that the long-only
  constraint is a covariance shrinkage, `Qtilde = Q - (d e' + e d')`, and
  argues for shrinking explicitly instead. The abstract changes to match.
  **This reverses the paper's opening claim and needs Raphael Hauser's
  agreement before it goes to arXiv.** It is a single commit
  (`Seven Sins v2: revise the abstract and introduction`) and can be
  reverted on its own.
- **Experiments.** Sins 1, 2 and 5, and the introduction, now carry
  numbers from a synthetic market whose covariance is known. In §3.5 they
  replace two sentences that only asserted the result.
- **Mathematical errors.** These are fixed in Sin 1 (the variance of the
  negative-eigenvalue portfolio had the wrong sign), Sin 4 (numerator and
  denominator of the Sharpe ratio; where it is undefined), Sin 6 (the
  lifted problem is an SOCP, not a QP) and the epigraph footnote. The
  noise threshold in Sin 2 comes from Marchenko–Pastur, not Wigner.
- **References.** Authors, years and pages are corrected, and solver URLs
  now point to addresses that still resolve.
- **Builds again.** `\DeclareMathOperator{\sig2}` broke current TeX Live.

## Reproducibility

Every number, table and figure in the experiments comes from `code/paper.py`.
None of them are typed into the LaTeX by hand. Everything is seeded except
the solver timings in Table 3.3, which depend on the machine. The 2013
figure `figs/volCon1.pdf` is the one hand-made input.

```
source/
├── sins.tex         the paper (SIAM class siamltex, inline bibliography)
├── siamltex.cls, siam10.clo, subeqn.clo
├── Makefile
├── code/            market.py (synthetic market), one module per experiment,
│                    and the driver paper.py
├── figs/            volCon1.pdf (2013) and generated figures
└── tables/          generated tables and numeric macros (numbers.tex)
```

## Building

You need [uv](https://astral.sh/uv) and a TeX installation with `pdflatex`.
Run these from `source/`:

| Command        | What it does                                                    |
|----------------|-----------------------------------------------------------------|
| `make assets`  | Run `code/paper.py` to regenerate `figs/` and `tables/` (~1 min) |
| `make compile` | Build `sins.pdf`, rerunning `make assets` first if any `code/*.py` changed |
| `make check`   | List inputs that `sins.tex` references but that are missing     |
| `make arxiv`   | Pack the LaTeX source, class files and generated inputs into `sins-arxiv.zip` |
| `make view`    | Open the PDF                                                    |
| `make clean`   | Delete LaTeX intermediates                                      |

The Python dependencies (numpy, scipy, cvxpy, clarabel, matplotlib) are
listed inline in `code/paper.py`, and `uv run` installs them automatically.
