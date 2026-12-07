"""Forest-Ecology-enhanced Dandelion Optimizer (FEDO).

FEDO keeps the three flight stages of the Dandelion Optimizer (DO; Zhao et al.,
Eng. Appl. Artif. Intell. 2022) - rising, descending, landing - and their
schedules (alpha, k, weather test, log-normal lift, Brownian descent, Levy landing),
and changes three components, each switchable for the factorial ablation:

kernel   - parent-referenced dispersal kernels. Every DO operator that depends on
           absolute coordinates is rewritten as a displacement relative to a
           reference seed, so the search is translation invariant:
             rainy rise   X*k                      -> H + k (X - H)
             descent      X - a b (Xbar - a b X)   -> X - a b (Xbar - X)
             landing      E + L a (E - X 2t/T)     -> H + L a (H - X)
hubs     - hub-tree guidance. Instead of one elite, each seed is attached to a hub
           drawn from the best P = ceil(p_hub N) seeds with log-rank weights
           (larger "mother trees" connect to more seedlings).
seedbank - safe-site establishment and soil seed-bank regeneration. A landed seed
           replaces its parent only if its site is at least as good (greedy
           establishment); failed seeds enter a bounded seed bank. A seed whose
           site has not improved for `stag_limit` consecutive generations is
           removed (a canopy gap) and the gap is recolonised by a germinant drawn
           between a banked seed and its hub (one extra FE per regeneration).

With kernel=hubs=seedbank=False the code path is the original DO.
"""
from __future__ import annotations

import math

import numpy as np

from fedo.core import init_uniform, levy

_SQRT2PI = math.sqrt(2.0 * math.pi)


def _lognpdf(x):
    # MATLAB lognpdf(x, 0, 1) for x > 0
    return np.exp(-0.5 * np.log(x) ** 2) / (x * _SQRT2PI)


def optimise(ev, pop_size, rng, kernel=True, hubs=True, seedbank=True, sb_mode="memory",
             p_hub=0.1, stag_limit=None, bank_factor=1.0, weather="do", cr=None, monitor=None, **_):
    """sb_mode (only used when seedbank=True):
       'memory' - generational flight; each lineage banks its best site, hubs are drawn
                  from the banked sites, stagnant lineages are regenerated (default);
       'greedy' - a landed seed replaces its parent only if it is no worse."""
    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub
    if stag_limit is None:
        stag_limit = max(10, D // 2)  # generations without improvement before a gap opens

    X = init_uniform(rng, N, lb, ub)
    fit = ev(X)
    best_i = int(np.argmin(fit))
    best_x, best_f = X[best_i].copy(), float(fit[best_i])
    # DO.m convention: t = 2..T with one population evaluation per iteration
    T = 1 + max(1, (ev.max_fes - N) // N)

    # DO's k schedule: q(t) = a t^2 + b t + c, k = 1 - rand*q(t)
    a_k = 1.0 / (T * T - 2 * T + 1)
    b_k = -2.0 * a_k
    c_k = 1.0 - a_k - b_k

    P = max(2, int(math.ceil(p_hub * N))) if hubs else 1
    w = np.log(P + 1.0) - np.log(np.arange(1, P + 1))
    w = w / w.sum()
    bank_cap = max(1, int(round(bank_factor * N)))
    bank = np.empty((0, D))
    fail = np.zeros(N, dtype=int)
    memory = seedbank and sb_mode == "memory"
    S, fS = X.copy(), fit.copy()  # banked best site of every lineage (memory mode)
    succ = np.zeros(N, dtype=bool)  # did the seed's last landing improve on its parent site?

    t = 1
    while not ev.exhausted:
        t += 1
        tt = min(t, T)
        # random draws in the order of DO.m: beta, alpha, k, weather test
        beta = rng.standard_normal((N, D))
        alpha = rng.random() * ((tt / T) ** 2 - 2.0 * tt / T + 1.0)
        k = 1.0 - rng.random() * (c_k + a_k * tt * tt + b_k * tt)

        # hub (reference seed) of every seed
        if hubs:
            ref, fref = (S, fS) if memory else (X, fit)
            top = np.argsort(fref, kind="stable")[:P]
            H = ref[top[rng.choice(P, size=N, p=w)]]
        else:
            H = np.broadcast_to(best_x, (N, D))

        # ---- rising stage -------------------------------------------------
        if weather == "do":  # one weather draw for the whole population (DO)
            clear = np.full(N, rng.standard_normal() < 1.5)
        elif weather == "informed":  # successful seeds stay near the canopy
            clear = ~succ
        elif weather == "informed_inv":  # successful seeds take the long flight
            clear = succ.copy()
        else:
            raise ValueError(weather)
        X1 = np.empty_like(X)
        if clear.any():  # clear weather: long-distance lift
            n_c = int(clear.sum())
            lam = np.abs(rng.standard_normal((n_c, D)))
            theta = (2.0 * rng.random(n_c) - 1.0) * math.pi
            row = 1.0 / np.exp(theta)
            vx, vy = row * np.cos(theta), row * np.sin(theta)
            NEW = rng.random((n_c, D)) * (ub - lb) + lb
            Xc = X[clear]
            X1[clear] = Xc + (alpha * vx * vy)[:, None] * _lognpdf(lam) * (NEW - Xc)
        if (~clear).any():  # rainy weather: seeds stay near the canopy
            r_ = ~clear
            X1[r_] = H[r_] + k * (X[r_] - H[r_]) if kernel else X[r_] * k
        X1 = np.clip(X1, lb, ub)

        # ---- descending stage --------------------------------------------
        Xm = X1.sum(axis=0) / N
        if kernel:
            X2 = X1 - alpha * beta * (Xm - X1)
        else:
            X2 = X1 - beta * alpha * (Xm - beta * alpha * X1)
        X2 = np.clip(X2, lb, ub)

        # ---- landing stage -----------------------------------------------
        step = levy(rng, (N, D), 1.5)
        if kernel:
            X3 = H + step * alpha * (H - X2)
        else:
            X3 = H + step * alpha * (H - X2 * (2.0 * tt / T))
        X3 = np.clip(X3, lb, ub)
        if cr is not None:  # anisotropic dispersal: displacement along a random subset of axes
            share = rng.random((N, 1)) if cr == "rand" else cr  # share of displaced axes per seed
            mask = rng.random((N, D)) < share
            mask[np.arange(N), rng.integers(D, size=N)] = True
            X3 = np.where(mask, X3, X)

        f3 = ev(X3)
        if monitor is not None:  # instrumentation hook (diagnosis experiments only)
            monitor(dict(fes=ev.fes, t=tt, T=T, X_parent=X, f_parent=fit, X1=X1, X2=X2, X3=X3, f3=f3, alpha=alpha,
                         H=np.asarray(H), best_x=best_x, best_f=best_f, clear=clear, succ_prev=succ.copy()))
        if f3.min() < best_f:
            i3 = int(np.argmin(f3)); best_f = float(f3[i3]); best_x = X3[i3].copy()

        if not seedbank:  # DO: the landing offspring replace the population, sorted
            succ = f3 < fit
            o = np.argsort(f3, kind="stable")
            X, fit, succ = X3[o], f3[o], succ[o]
        else:
            if memory:
                ok = f3 < fS
                S = np.where(ok[:, None], X3, S); fS = np.where(ok, f3, fS)
                X, fit = X3, f3
            else:
                ok = f3 <= fit
                X = np.where(ok[:, None], X3, X); fit = np.where(ok, f3, fit)
            fail = np.where(ok, 0, fail + 1)
            succ = ok.copy()
            if (~ok).any():  # failed seeds become dormant in the soil seed bank
                bank = np.vstack([bank, X3[~ok]])
                if bank.shape[0] > bank_cap:
                    bank = bank[rng.choice(bank.shape[0], size=bank_cap, replace=False)]
            # canopy gaps: stagnant lineages (never the best one) are regenerated
            ref_f = fS if memory else fit
            ib = int(np.argmin(ref_f))
            gaps = np.flatnonzero(fail >= stag_limit)
            gaps = gaps[gaps != ib]
            if gaps.size and not ev.exhausted:
                src = bank[rng.integers(bank.shape[0], size=gaps.size)] if bank.shape[0] \
                    else init_uniform(rng, gaps.size, lb, ub)
                ref = S if memory else X
                if hubs:
                    top = np.argsort(ref_f, kind="stable")[:P]
                    Hg = ref[top[rng.choice(P, size=gaps.size, p=w)]]
                else:
                    Hg = np.broadcast_to(ref[ib], (gaps.size, D))
                Xg = np.clip(src + rng.random((gaps.size, D)) * (Hg - src), lb, ub)
                fg = ev(Xg)
                X[gaps] = Xg; fit[gaps] = fg; fail[gaps] = 0
                if memory:
                    S[gaps] = Xg; fS[gaps] = fg
                if fg.min() < best_f:
                    ig = int(np.argmin(fg)); best_f = float(fg[ig]); best_x = Xg[ig].copy()
        if ev.track_population:
            ev.log_population(X)
