"""Forest-Ecology-enhanced Dandelion Optimizer (FEDO).

FEDO keeps the flight of the Dandelion Optimizer (DO; Zhao et al., Eng. Appl. Artif.
Intell. 2022, 114, 105075) - rising, descending and landing, the alpha and k schedules,
the log-normal lift, the Brownian descent, the Levy landing, clipping after every stage
and the generational replacement of the population - and changes three components.
Each can be switched off for the factorial ablation; with all three off the code path
is DO.m (same random draws in the same order).

prk  Parent-referenced dispersal kernels.  Every DO operator that depends on absolute
     coordinates is written as a displacement relative to a reference seed, and the
     landing displaces the parent site only along a random subset of axes:
         rainy rise   X k                        ->  H + k (X - H)
         descent      X - a b (Xbar - a b X)     ->  X - a b (Xbar - X)
         landing      E + L a (E - X 2t/T)       ->  H + L a (H - X2)
         new site     every coordinate moved     ->  coordinate j moved with prob. s_i,
                                                     s_i ~ U(0, 1) per seed and generation
htg  Hub-tree guidance.  Instead of the single elite E, every seed is attached to a hub
     drawn from the best P = ceil(p_hub N) seeds of the current population with
     log-rank weights (a few large trees connect to many seedlings).
ids  Informed dispersal switch.  DO draws one weather state for the whole population
     (clear with probability ~0.93).  Under ids each seed's pappus responds to its own
     record: a seed whose last landing improved on its parent's site keeps the pappus
     open (long-distance clear-weather rise), a seed whose landing failed closes it
     (short-distance rainy-weather rise next to its hub).
"""
from __future__ import annotations

import math

import numpy as np

from fedo.core import init_uniform, levy

_SQRT2PI = math.sqrt(2.0 * math.pi)


def _lognpdf(x):
    """MATLAB lognpdf(x, 0, 1); 0 for x <= 0."""
    out = np.zeros_like(x)
    pos = x > 0
    xp = x[pos]
    out[pos] = np.exp(-0.5 * np.log(xp) ** 2) / (xp * _SQRT2PI)
    return out


def optimise(ev, pop_size, rng, prk=True, htg=True, ids=True, p_hub=0.1, share="rand",
             elite_hub=False, ties=False, monitor=None, **_):
    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub

    X = init_uniform(rng, N, lb, ub)
    fit = ev(X)
    best_i = int(np.argmin(fit))
    best_x, best_f = X[best_i].copy(), float(fit[best_i])
    # DO.m convention: t = 1 is the initial population, t = 2..T one evaluation each
    T = 1 + max(1, (ev.max_fes - N) // N)
    a_k = 1.0 / (T * T - 2 * T + 1)  # k schedule of DO.m: q(t) = a t^2 + b t + c
    b_k = -2.0 * a_k
    c_k = 1.0 - a_k - b_k

    P = max(2, int(math.ceil(p_hub * N))) if htg else 1
    w = np.log(P + 1.0) - np.log(np.arange(1, P + 1))
    w = w / w.sum()
    succ = np.ones(N, dtype=bool)  # last landing improved on the parent site? (all open at start)
    rows = np.arange(N)

    t = 1
    while not ev.exhausted:
        t += 1
        tt = min(t, T)
        # random draws in the order of DO.m: beta, alpha, k, weather
        beta = rng.standard_normal((N, D))
        alpha = rng.random() * ((tt / T) ** 2 - 2.0 * tt / T + 1.0)
        k = 1.0 - rng.random() * (c_k + a_k * tt * tt + b_k * tt)

        # reference seed of every seed: one of P hub trees, or the single elite (DO)
        if htg:
            if elite_hub:  # the best site found so far always belongs to the hub pool
                pool, fpool = np.vstack([best_x[None], X]), np.concatenate([[best_f], fit])
            else:
                pool, fpool = X, fit
            top = np.argsort(fpool, kind="stable")[:P]
            H = pool[top[rng.choice(P, size=N, p=w)]]
        else:
            H = np.broadcast_to(best_x, (N, D))

        # ---- rising stage
        if ids:
            clear = succ.copy()
        else:
            clear = np.full(N, rng.standard_normal() < 1.5)
        X1 = np.empty_like(X)
        if clear.any():  # clear weather, pappus open: long-distance lift
            n_c = int(clear.sum())
            lam = np.abs(rng.standard_normal((n_c, D)))
            theta = (2.0 * rng.random(n_c) - 1.0) * math.pi
            row = 1.0 / np.exp(theta)
            vx, vy = row * np.cos(theta), row * np.sin(theta)
            NEW = rng.random((n_c, D)) * (ub - lb) + lb
            Xc = X[clear]
            X1[clear] = Xc + (alpha * vx * vy)[:, None] * _lognpdf(lam) * (NEW - Xc)
        if not clear.all():  # rainy weather, pappus closed: the seed stays near the canopy
            r_ = ~clear
            X1[r_] = H[r_] + k * (X[r_] - H[r_]) if prk else X[r_] * k
        X1 = np.clip(X1, lb, ub)

        # ---- descending stage
        Xm = X1.sum(axis=0) / N
        if prk:
            X2 = X1 - alpha * beta * (Xm - X1)
        else:
            X2 = X1 - beta * alpha * (Xm - beta * alpha * X1)
        X2 = np.clip(X2, lb, ub)

        # ---- landing stage
        step = levy(rng, (N, D), 1.5)
        if prk:
            X3 = H + step * alpha * (H - X2)
        else:
            X3 = H + step * alpha * (H - X2 * (2.0 * tt / T))
        X3 = np.clip(X3, lb, ub)
        if prk:  # the parent site is displaced only along a random subset of axes
            s = rng.random((N, 1)) if share == "rand" else float(share)
            moved = rng.random((N, D)) < s
            moved[rows, rng.integers(D, size=N)] = True
            X3 = np.where(moved, X3, X)

        f3 = ev(X3)
        if monitor is not None:  # instrumentation hook (diagnosis experiments only)
            monitor(dict(fes=ev.fes, t=tt, T=T, X_parent=X, f_parent=fit, X1=X1, X2=X2, X3=X3,
                         f3=f3, alpha=alpha, H=np.asarray(H), best_x=best_x, best_f=best_f,
                         clear=clear, succ_prev=succ.copy()))
        if f3.min() < best_f:
            i3 = int(np.argmin(f3))
            best_f = float(f3[i3])
            best_x = X3[i3].copy()

        # generational replacement, sorted best-first as in DO.m
        succ = (f3 <= fit) if ties else (f3 < fit)
        o = np.argsort(f3, kind="stable")
        X, fit, succ = X3[o], f3[o], succ[o]
        if ev.track_population:
            ev.log_population(X)
