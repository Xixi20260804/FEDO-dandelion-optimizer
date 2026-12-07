"""FEDO with the two parts of PRK as separate switches (revision 1).

PRK of the submitted paper = coordinate rewrite (R) + binomial crossover mask (M).
  rewrite=True : rainy rise H + k (X - H), descent X - a b (Xbar - X), landing H + L a (H - X2)
  rewrite=False: DO's operators X k, X - b a (Xbar - b a X), H + L a (H - X2 * 2t/T)
  mask=True    : the landing point replaces coordinate j of the parent with probability s_i
                 (s_i ~ U(0,1) per seed and generation) plus one forced coordinate
  mask=False   : every coordinate is replaced (DO)
With rewrite = mask = prk the code path, including the order of the random draws, is that of
fedo/algorithms/fedo_final.py of the submission (checked bit for bit by tests_rev/selftest_fedo_rev.py).
"""
from __future__ import annotations

import math

import numpy as np

from fedo.core import init_uniform, levy

_SQRT2PI = math.sqrt(2.0 * math.pi)


def _lognpdf(x):
    out = np.zeros_like(x)
    pos = x > 0
    xp = x[pos]
    out[pos] = np.exp(-0.5 * np.log(xp) ** 2) / (xp * _SQRT2PI)
    return out


def optimise(ev, pop_size, rng, prk=True, rewrite=None, mask=None, htg=True, ids=True, p_hub=0.1,
             share="rand", monitor=None, **_):
    rewrite = prk if rewrite is None else bool(rewrite)
    mask = prk if mask is None else bool(mask)
    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub

    X = init_uniform(rng, N, lb, ub)
    fit = ev(X)
    best_i = int(np.argmin(fit))
    best_x, best_f = X[best_i].copy(), float(fit[best_i])
    T = 1 + max(1, (ev.max_fes - N) // N)
    a_k = 1.0 / (T * T - 2 * T + 1)
    b_k = -2.0 * a_k
    c_k = 1.0 - a_k - b_k

    P = max(2, int(math.ceil(p_hub * N))) if htg else 1
    w = np.log(P + 1.0) - np.log(np.arange(1, P + 1))
    w = w / w.sum()
    succ = np.ones(N, dtype=bool)
    rows = np.arange(N)

    t = 1
    while not ev.exhausted:
        t += 1
        tt = min(t, T)
        beta = rng.standard_normal((N, D))
        alpha = rng.random() * ((tt / T) ** 2 - 2.0 * tt / T + 1.0)
        k = 1.0 - rng.random() * (c_k + a_k * tt * tt + b_k * tt)

        if htg:
            top = np.argsort(fit, kind="stable")[:P]
            H = X[top[rng.choice(P, size=N, p=w)]]
        else:
            H = np.broadcast_to(best_x, (N, D))

        if ids:
            clear = succ.copy()
        else:
            clear = np.full(N, rng.standard_normal() < 1.5)
        X1 = np.empty_like(X)
        if clear.any():
            n_c = int(clear.sum())
            lam = np.abs(rng.standard_normal((n_c, D)))
            theta = (2.0 * rng.random(n_c) - 1.0) * math.pi
            row = 1.0 / np.exp(theta)
            vx, vy = row * np.cos(theta), row * np.sin(theta)
            NEW = rng.random((n_c, D)) * (ub - lb) + lb
            Xc = X[clear]
            X1[clear] = Xc + (alpha * vx * vy)[:, None] * _lognpdf(lam) * (NEW - Xc)
        if not clear.all():
            r_ = ~clear
            X1[r_] = H[r_] + k * (X[r_] - H[r_]) if rewrite else X[r_] * k
        X1 = np.clip(X1, lb, ub)

        Xm = X1.sum(axis=0) / N
        if rewrite:
            X2 = X1 - alpha * beta * (Xm - X1)
        else:
            X2 = X1 - beta * alpha * (Xm - beta * alpha * X1)
        X2 = np.clip(X2, lb, ub)

        step = levy(rng, (N, D), 1.5)
        if rewrite:
            X3 = H + step * alpha * (H - X2)
        else:
            X3 = H + step * alpha * (H - X2 * (2.0 * tt / T))
        X3 = np.clip(X3, lb, ub)
        if mask:
            s = rng.random((N, 1)) if share == "rand" else float(share)
            moved = rng.random((N, D)) < s
            moved[rows, rng.integers(D, size=N)] = True
            X3 = np.where(moved, X3, X)

        f3 = ev(X3)
        if monitor is not None:
            monitor(dict(fes=ev.fes, t=tt, T=T, X_parent=X, f_parent=fit, X1=X1, X2=X2, X3=X3, f3=f3,
                         alpha=alpha, H=np.asarray(H), best_x=best_x, best_f=best_f, clear=clear))
        if f3.min() < best_f:
            i3 = int(np.argmin(f3))
            best_f = float(f3[i3])
            best_x = X3[i3].copy()

        succ = f3 < fit
        o = np.argsort(f3, kind="stable")
        X, fit, succ = X3[o], f3[o], succ[o]
