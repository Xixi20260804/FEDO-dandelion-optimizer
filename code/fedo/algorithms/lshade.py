"""L-SHADE: SHADE 1.1 with Linear Population Size Reduction.

Reference
    R. Tanabe, A. S. Fukunaga, "Improving the search performance of SHADE using
    linear population size reduction", 2014 IEEE Congress on Evolutionary
    Computation (CEC), Beijing, China, 2014, pp. 1658-1665.
    doi:10.1109/CEC.2014.6900380

Reconstructed from the paper and from the authors' C++ reference code for the
CEC 2014 competition, "L-SHADE ... Version: 1.1  Date: 9/Jun/2014, written by
Ryoji Tanabe" (lshade.cc / search_algorithm.cc / de.h / main.cc).  The official
code is followed where it differs from the paper; see specs/lshade.md.

Population sizing is part of the published method: N_init = round(18 D),
N_min = 4, linear reduction driven by the FE counter.  The ``pop_size``
argument of the common API is therefore ignored.

Semantics kept from the reference code
  * generational (synchronous) DE: all trial vectors of generation G are built
    from P_G, evaluated as one batch, then one-to-one selection (u replaces x
    if f(u) <= f(x));
  * parents beaten strictly (f(u) < f(x)) go to the archive (v1.1 order: the
    parent is archived *before* it is overwritten), successful F, CR and
    |delta f| feed the weighted-Lehmer memory update;
  * archive full -> a uniformly random archive slot is overwritten;
  * after every generation N_{G+1} = round((N_min - N_init) / MAX_NFE * NFE + N_init),
    the worst individuals are deleted, |A| = int(N * r_arc), p_num = round(N p) (>= 2).
"""
from __future__ import annotations

import numpy as np

from fedo.core import init_uniform


def _cround(x: float) -> int:
    """C/C++ ``round`` (half away from zero) for the non-negative values used here."""
    return int(np.floor(x + 0.5))


def _assign_random_slots(archive, rows, arc_size, rng):
    """Sequentially overwrite uniformly random slots in [0, arc_size) with ``rows``.

    Equivalent to the reference loop ``archive[rand() % arc_size] = x`` executed
    row by row: when a slot is drawn more than once, the last row wins.
    """
    slots = rng.integers(0, arc_size, size=rows.shape[0])
    # keep the last occurrence of every slot
    rev = slots[::-1]
    uniq, first_in_rev = np.unique(rev, return_index=True)
    last_idx = rows.shape[0] - 1 - first_in_rev
    archive[uniq] = rows[last_idx]


def optimise(ev, pop_size, rng, r_ninit=18.0, n_min=4, memory_size=6,
             arc_rate=2.6, p_best_rate=0.11, **params):
    D = ev.dim
    lb, ub = ev.lb, ev.ub
    max_fes = ev.max_fes
    H = int(memory_size)

    # ---- initialisation (main.cc: g_pop_size = (int)round(D * 18)) ----
    NP = _cround(D * r_ninit)
    N_init = NP
    X = init_uniform(rng, NP, lb, ub)
    fit = ev(X)
    ev.log_population(X)
    if ev.exhausted:
        return

    arc_size = _cround(NP * arc_rate)          # setSHADEParameters(): (int)round(N * r_arc)
    archive = np.empty((max(arc_size, 1), D))
    arc_count = 0

    M_F = np.full(H, 0.5)
    M_CR = np.full(H, 0.5)
    k = 0                                       # memory position
    p_num = _cround(NP * p_best_rate)

    while not ev.exhausted:
        ar = np.arange(NP)
        order = np.argsort(fit, kind="stable")  # ascending fitness

        # ---- control parameters from the success-history memory ----
        r = rng.integers(0, H, size=NP)
        mu_f = M_F[r]
        mu_cr = M_CR[r]
        CR = np.clip(rng.normal(mu_cr, 0.1), 0.0, 1.0)
        CR[mu_cr == -1.0] = 0.0                 # terminal value
        F = mu_f + 0.1 * np.tan(np.pi * (rng.random(NP) - 0.5))   # Cauchy(mu_F, 0.1)
        bad = F <= 0.0
        while bad.any():                        # regenerate until F > 0
            F[bad] = mu_f[bad] + 0.1 * np.tan(np.pi * (rng.random(bad.sum()) - 0.5))
            bad = F <= 0.0
        F = np.minimum(F, 1.0)

        # ---- current-to-pbest/1 with archive ----
        pbest = order[rng.integers(0, p_num, size=NP)]
        r1 = rng.integers(0, NP - 1, size=NP)
        r1 += (r1 >= ar)                         # uniform over {0..NP-1} \ {i}
        n_union = NP + arc_count
        r2 = rng.integers(0, n_union, size=NP)
        bad = (r2 == ar) | (r2 == r1)
        while bad.any():
            r2[bad] = rng.integers(0, n_union, size=bad.sum())
            bad = (r2 == ar) | (r2 == r1)
        PA = np.vstack((X, archive[:arc_count])) if arc_count else X
        Fc = F[:, None]
        V = X + Fc * (X[pbest] - X) + Fc * (X[r1] - PA[r2])

        # ---- binomial crossover (rand < CR or j == j_rand) ----
        mask = rng.random((NP, D)) < CR[:, None]
        mask[ar, rng.integers(0, D, size=NP)] = True
        U = np.where(mask, V, X)

        # ---- bound handling: midpoint between violated bound and parent ----
        lo = U < lb
        hi = U > ub
        U = np.where(lo, (lb + X) / 2.0, U)
        U = np.where(hi, (ub + X) / 2.0, U)

        fu = ev(U)

        # ---- selection, archive, success memory ----
        better = fu < fit
        replace = better | (fu == fit)
        idx_b = np.flatnonzero(better)
        if idx_b.size:
            if arc_size > 1:
                parents = X[idx_b]
                m = min(arc_size - arc_count, idx_b.size)
                if m > 0:
                    archive[arc_count:arc_count + m] = parents[:m]
                    arc_count += m
                if m < idx_b.size:
                    _assign_random_slots(archive, parents[m:], arc_size, rng)
            S_F = F[idx_b]
            S_CR = CR[idx_b]
            df = np.abs(fit[idx_b] - fu[idx_b])
        X = np.where(replace[:, None], U, X)
        fit = np.where(replace, fu, fit)
        ev.log_population(X)

        if idx_b.size:
            tot = df.sum()
            if not np.isfinite(tot) or tot <= 0.0:  # robustness guard (non-finite parents only)
                w = np.full(idx_b.size, 1.0 / idx_b.size)
            else:
                w = df / tot
            M_F[k] = np.sum(w * S_F * S_F) / np.sum(w * S_F)
            s_cr = np.sum(w * S_CR)
            M_CR[k] = -1.0 if s_cr == 0.0 else np.sum(w * S_CR * S_CR) / s_cr
            k = (k + 1) % H

        if ev.exhausted:
            break

        # ---- linear population size reduction (driven by the FE counter) ----
        plan = _cround((n_min - N_init) / float(max_fes) * ev.fes + N_init)
        if NP > plan:
            red = NP - plan
            if NP - red < n_min:
                red = NP - n_min
            worst = np.argsort(-fit, kind="stable")[:red]
            keep = np.ones(NP, dtype=bool)
            keep[worst] = False
            X = X[keep]
            fit = fit[keep]
            NP = X.shape[0]
            arc_size = int(NP * arc_rate)       # C++: int = double (truncation)
            arc_count = min(arc_count, arc_size)
            p_num = _cround(NP * p_best_rate)
            if p_num <= 1:
                p_num = 2
