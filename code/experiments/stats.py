"""Statistics used in the paper: Friedman mean ranks, Friedman / Iman-Davenport tests,
Holm and Nemenyi post hoc procedures against a control, Wilcoxon rank-sum W/T/L."""
from __future__ import annotations

import os

import numpy as np
from scipy import stats

ERR_FLOOR = 1e-8  # errors below this value are treated as ties (CEC convention)


def load(out, spec, fid, dim):
    from experiments.run_bench import cell_path
    d = np.load(cell_path(out, spec, fid, dim))
    return {k: d[k] for k in d.files}


def errors(out, spec, fid, dim):
    e = load(out, spec, fid, dim)["errors"]
    return np.maximum(e, ERR_FLOOR)


def mean_matrix(out, specs, fids, dim, stat="mean"):
    """(n_functions, n_algorithms) matrix of the mean (or median) final error."""
    agg = np.mean if stat == "mean" else np.median
    return np.array([[agg(errors(out, s, f, dim)) for s in specs] for f in fids])


def friedman(M):
    """M: (N problems, k algorithms), smaller is better. Returns mean ranks and tests."""
    N, k = M.shape
    R = np.array([stats.rankdata(row) for row in M])
    mr = R.mean(axis=0)
    chi2 = 12 * N / (k * (k + 1)) * (np.sum(mr ** 2) - k * (k + 1) ** 2 / 4)
    p_chi2 = stats.chi2.sf(chi2, k - 1)
    ff = (N - 1) * chi2 / (N * (k - 1) - chi2) if N * (k - 1) - chi2 > 0 else np.inf
    p_ff = stats.f.sf(ff, k - 1, (k - 1) * (N - 1))
    return dict(ranks=R, mean_ranks=mr, chi2=chi2, df=k - 1, p_chi2=p_chi2, ff=ff, p_ff=p_ff, N=N, k=k)


def holm_vs_control(mean_ranks, N, control=0, alpha=0.05):
    k = len(mean_ranks)
    se = np.sqrt(k * (k + 1) / (6.0 * N))
    out = []
    for j in range(k):
        if j == control:
            continue
        z = (mean_ranks[j] - mean_ranks[control]) / se
        p = 2 * stats.norm.sf(abs(z))
        out.append([j, z, p])
    out.sort(key=lambda x: x[2])
    m = len(out)
    adj, running = [], 0.0
    for i, (j, z, p) in enumerate(out):
        running = max(running, min(1.0, (m - i) * p))
        adj.append(dict(alg=j, z=z, p=p, p_holm=running, reject=running < alpha))
    return sorted(adj, key=lambda d: d["alg"])


def nemenyi_cd(k, N, alpha=0.05):
    q = stats.studentized_range.ppf(1 - alpha, k, np.inf) / np.sqrt(2.0)
    return q * np.sqrt(k * (k + 1) / (6.0 * N))


def wilcoxon_wtl(e_ctrl, e_other, alpha=0.05):
    """Two-sided Wilcoxon rank-sum test of the control against another algorithm.
    Returns '+' (control significantly better), '-' (significantly worse) or '='."""
    e_ctrl, e_other = np.asarray(e_ctrl), np.asarray(e_other)
    if np.allclose(e_ctrl, e_other):
        return "=", 1.0
    p = stats.ranksums(e_ctrl, e_other).pvalue
    if not np.isfinite(p) or p >= alpha:
        return "=", p
    return ("+" if np.median(e_ctrl) < np.median(e_other) or
            (np.median(e_ctrl) == np.median(e_other) and e_ctrl.mean() < e_other.mean()) else "-"), p
