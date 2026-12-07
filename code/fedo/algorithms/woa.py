"""Whale Optimization Algorithm (WOA).

Mirjalili, S.; Lewis, A. The Whale Optimization Algorithm.
Advances in Engineering Software 2016, 95, 51-67. doi:10.1016/j.advengsoft.2016.01.008

Faithful port of the authors' official MATLAB code (WOA.m, "source codes demo 1.0",
https://github.com/alimirjalili/WOA). Spec: _work/specs/woa.md

Semantics kept from WOA.m
  * one main-loop iteration = clip -> evaluate all N whales -> update leader (best so far)
    -> compute a, a2 -> move every whale in place, agent by agent; the initial population
    is evaluated inside the first iteration (T iterations cost T*N FEs);
  * A, C, l and p are scalars per whale (not per dimension);
  * l = (a2 - 1)*rand + 1 with a2 decreasing linearly from -1 to -2, i.e. l ~ U[a2, 1]
    (the paper states l ~ U[-1, 1]; the official code is followed); b = 1;
  * exploration (p < 0.5, |A| >= 1) draws a NEW random whale for every dimension j and
    reads it from the population that is being overwritten in place: whales with a
    smaller index already hold their new (unclipped) position of this iteration;
  * boundary rule: components outside [lb, ub] are set to the violated bound (clipping)
    immediately before evaluation.
Vectorisation: encircling and spiral moves depend only on the whale's own old position and
the leader, so they are computed for all whales at once; exploration moves are then
processed in increasing whale index, gathering X_rand(j) from the new row if its index is
smaller than i and from the old row otherwise. This reproduces the in-place MATLAB loop
exactly.
"""
import numpy as np

from fedo.core import init_uniform

DEFAULTS = dict(
    b=1.0,         # spiral shape constant, WOA.m "b=1"
    a_init=2.0,    # a: 2 -> 0 linearly (Eq. 2.3; WOA.m)
    a2_init=-1.0,  # a2: -1 -> -2 linearly (WOA.m), lower end of l's range
)


def optimise(ev, pop_size, rng, **params):
    unknown = set(params) - set(DEFAULTS)
    if unknown:
        raise TypeError(f"woa: unknown parameter(s) {sorted(unknown)}")
    p_ = {**DEFAULTS, **params}
    b, a_init, a2_init = float(p_["b"]), float(p_["a_init"]), float(p_["a2_init"])

    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub
    T = max(1, ev.max_fes // N)   # constant N FEs per iteration, no separate init FEs
    cols = np.arange(D)

    X = init_uniform(rng, N, lb, ub)
    leader_pos = np.zeros(D); leader_f = np.inf

    t = 0
    while not ev.exhausted:
        X = np.clip(X, lb, ub)
        fit = ev(X)
        ev.log_population(X)
        ib = int(np.argmin(fit))            # first index of the minimum == sequential strict '<'
        if fit[ib] < leader_f:
            leader_f = float(fit[ib]); leader_pos = X[ib].copy()
        if ev.exhausted:
            break

        tt = min(t, T)
        a = a_init - tt * (a_init / T)              # a = 2 - t*(2/Max_iter)
        a2 = a2_init + tt * (-1.0 / T)              # a2 = -1 + t*((-1)/Max_iter)

        r1 = rng.random(N); r2 = rng.random(N)
        A = 2.0 * a * r1 - a                        # Eq. (2.3), scalar per whale
        C = 2.0 * r2                                # Eq. (2.4), scalar per whale
        l = (a2 - 1.0) * rng.random(N) + 1.0        # WOA.m: l=(a2-1)*rand+1
        p = rng.random(N)                           # Eq. (2.6)

        X_old = X
        X_new = X_old.copy()
        enc = (p < 0.5) & (np.abs(A) < 1.0)
        exp_ = (p < 0.5) & ~(np.abs(A) < 1.0)
        spi = p >= 0.5

        # Shrinking encircling, Eqs. (2.1)-(2.2)
        if enc.any():
            Ae, Ce = A[enc, None], C[enc, None]
            X_new[enc] = leader_pos - Ae * np.abs(Ce * leader_pos - X_old[enc])
        # Spiral update, Eq. (2.5)
        if spi.any():
            ls = l[spi, None]
            X_new[spi] = (np.abs(leader_pos - X_old[spi]) * np.exp(b * ls)
                          * np.cos(ls * 2.0 * np.pi) + leader_pos)
        # Search for prey, Eqs. (2.7)-(2.8): sequential in whale index (in-place semantics)
        for i in np.flatnonzero(exp_):
            k = rng.integers(0, N, size=D)          # rand_leader_index, one per dimension
            xr = np.where(k < i, X_new[k, cols], X_old[k, cols])
            X_new[i] = xr - A[i] * np.abs(C[i] * xr - X_old[i])

        X = X_new
        t += 1
