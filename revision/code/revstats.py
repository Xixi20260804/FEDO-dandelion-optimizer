"""Statistics for the revision read-outs (E3 and E11).

Conventions
- Errors below 1e-8 are ties (CEC convention, as in the submission).
- Per function: rank-sum test (independent runs) and signed-rank test on seed-matched pairs; '+' means the
  first algorithm (FEDO) is significantly better at alpha = 0.05, '-' significantly worse, '=' otherwise.
- Per dimension: Wilcoxon signed-rank test over functions on the log10 mean errors (paired by function),
  Holm correction within the family {FEDO vs each competitor} of a table and dimension.
- A12 = P(X < Y) + 0.5 P(X = Y) for minimisation (X = first algorithm): 0.5 no effect, 1 X always better.
- Pooled CIs resample functions (all dimensions of a function together), never function-dimension pairs.
"""
from __future__ import annotations

import numpy as np
from scipy import stats

FLOOR = 1e-8
ALPHA = 0.05


def floor(e):
    return np.maximum(np.asarray(e, float), FLOOR)


# ------------------------------------------------------------------ Friedman
def friedman(M):
    """M (N problems, k algorithms), smaller is better."""
    N, k = M.shape
    R = np.array([stats.rankdata(row) for row in M])
    mr = R.mean(axis=0)
    chi2 = 12 * N / (k * (k + 1)) * (np.sum(mr ** 2) - k * (k + 1) ** 2 / 4)
    p = stats.chi2.sf(chi2, k - 1)
    return dict(ranks=R, mean_ranks=mr, chi2=float(chi2), p=float(p), N=N, k=k, cd=float(nemenyi_cd(k, N)))


def nemenyi_cd(k, N, alpha=ALPHA):
    q = stats.studentized_range.ppf(1 - alpha, k, np.inf) / np.sqrt(2.0)
    return q * np.sqrt(k * (k + 1) / (6.0 * N))


def holm(pvals):
    """Holm-adjusted p-values (same order as input)."""
    p = np.asarray(pvals, float)
    m = len(p)
    order = np.argsort(p)
    adj = np.empty(m)
    run = 0.0
    for i, j in enumerate(order):
        run = max(run, min(1.0, (m - i) * p[j]))
        adj[j] = run
    return adj


# ------------------------------------------------------------------ per function
def ranksum_sign(x, y):
    x, y = floor(x), floor(y)
    if np.allclose(x, y) or (np.all(x == FLOOR) and np.all(y == FLOOR)):
        return "=", 1.0
    p = stats.ranksums(x, y).pvalue
    if not np.isfinite(p) or p >= ALPHA:
        return "=", float(p)
    better = np.median(x) < np.median(y) or (np.median(x) == np.median(y) and x.mean() < y.mean())
    return ("+" if better else "-"), float(p)


def signedrank_sign(x, y):
    """Seed-matched pairs (x[i], y[i] share the seed)."""
    x, y = floor(x), floor(y)
    d = x - y
    nz = d != 0
    if nz.sum() == 0:
        return "=", 1.0
    try:
        p = stats.wilcoxon(x, y, zero_method="wilcox").pvalue
    except ValueError:
        return "=", 1.0
    if not np.isfinite(p) or p >= ALPHA:
        return "=", float(p)
    r = stats.rankdata(np.abs(d[nz]))
    wplus, wminus = r[d[nz] > 0].sum(), r[d[nz] < 0].sum()
    return ("+" if wminus > wplus else "-"), float(p)


def a12(x, y):
    """P(X < Y) + 0.5 P(X = Y) on floored errors (smaller is better)."""
    x, y = floor(x), floor(y)
    C = (x[:, None] < y[None, :]) + 0.5 * (x[:, None] == y[None, :])
    return float(C.mean())


def a12_ci(x, y, B=1000, seed=0):
    x, y = floor(x), floor(y)
    C = (x[:, None] < y[None, :]) + 0.5 * (x[:, None] == y[None, :])
    rng = np.random.default_rng(seed)
    m, n = C.shape
    bs = np.empty(B)
    for b in range(B):
        bs[b] = C[rng.integers(m, size=m)][:, rng.integers(n, size=n)].mean()
    return float(C.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


# ------------------------------------------------------------------ per dimension, over functions
def over_functions(log_ctrl, log_other):
    """Wilcoxon signed-rank over functions on log10 mean errors. Returns (p, n_better, n_worse, median diff)."""
    d = np.asarray(log_ctrl) - np.asarray(log_other)
    nz = np.abs(d) > 1e-12
    if nz.sum() == 0:
        return 1.0, 0, 0, 0.0
    try:
        p = float(stats.wilcoxon(d[nz]).pvalue)
    except ValueError:
        p = 1.0
    return p, int((d < -1e-12).sum()), int((d > 1e-12).sum()), float(np.median(d))


# ------------------------------------------------------------------ cluster bootstrap over functions
def cluster_boot(stat_fn, n_funcs, B=2000, seed=0):
    """stat_fn(idx) -> float, idx = resampled function indices (with replacement)."""
    rng = np.random.default_rng(seed)
    full = stat_fn(np.arange(n_funcs))
    bs = np.array([stat_fn(rng.integers(n_funcs, size=n_funcs)) for _ in range(B)])
    return float(full), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def boot_mean_diff(x, y, paired=True, B=2000, seed=0):
    x, y = np.asarray(x, float), np.asarray(y, float)
    rng = np.random.default_rng(seed)
    if paired:
        d = x - y
        bs = np.array([d[rng.integers(d.size, size=d.size)].mean() for _ in range(B)])
        return float(d.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))
    bs = np.array([x[rng.integers(x.size, size=x.size)].mean() - y[rng.integers(y.size, size=y.size)].mean()
                   for _ in range(B)])
    return float(x.mean() - y.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def fmt_p(p):
    if p is None or not np.isfinite(p):
        return "n/a"
    return f"{p:.1e}" if p < 1e-3 else f"{p:.3f}"
