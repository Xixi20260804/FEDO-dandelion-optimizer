"""Random Walks strategy-based Dandelion Optimizer (RW-DO).

Eker, E. Development of Random Walks Strategy-Based Dandelion Optimizer and
Its Application to Engineering Design Problems. IEEE Access 2025, 13,
56547-56575. doi:10.1109/ACCESS.2025.3554505

No official RW-DO code is available. RW-DO = DO + one operator: the mean
position used by the descending stage is perturbed by a random walk, eq. (16)

    x_mean <- x_mean + (W * sum_{i=1}^{N} X_i) * (0.5 - rand(1)),  W = 300.

Every inherited operator follows the official DO MATLAB code (fedo/algorithms/
do.py), as in Algorithm 1 of the paper (rise -> decline with eq. 16 ->
land -> sort -> elite update). See specs/rwdo.md.

``typeset_literal=True`` reproduces two apparent typesetting slips of the
paper instead (beta_t = 2t/T in eq. 13, and the landing factor sigma instead of
delta = 2t/T in eq. 14); it is provided only for sensitivity checks.
"""
from math import gamma, pi, sin

import numpy as np

from fedo.core import init_uniform
from fedo.algorithms.do import rising, landing, schedule_T


def _levy_sigma(beta=1.5):
    num = gamma(1 + beta) * sin(pi * beta / 2)
    den = gamma((1 + beta) / 2) * beta * 2 ** ((beta - 1) / 2)
    return (num / den) ** (1 / beta)


def optimise(ev, pop_size, rng, W=300.0, levy_beta=1.5, levy_scale=1.0,
             typeset_literal=False, **params):
    lb, ub = ev.lb, ev.ub
    N = int(pop_size)
    X = init_uniform(rng, N, lb, ub)
    fit = ev(X)
    order = np.argsort(fit, kind="stable")
    best_x = X[order[0]].copy()
    best_f = fit[order[0]]
    T = 1 + schedule_T(ev.max_fes, N, N)       # DO.m convention, t = 2..T
    t = 2
    while not ev.exhausted:
        tt = min(t, T)
        # rise stage (DO.m)
        X, alpha, beta = rising(rng, X, tt, T, lb, ub)
        if typeset_literal:
            beta = np.full_like(beta, 2.0 * tt / T)
        # decline stage with the random-walk mean, eqs. (13) and (16)
        X_mean = X.sum(axis=0) / N
        X_mean = X_mean + (W * X.sum(axis=0)) * (0.5 - rng.random())
        X = np.clip(X - beta * alpha * (X_mean - beta * alpha * X), lb, ub)
        # land stage (DO.m, eq. 14)
        delta = _levy_sigma(levy_beta) if typeset_literal else 2.0 * tt / T
        X = landing(rng, X, best_x, alpha, delta, lb, ub, levy_beta, levy_scale)
        fit = ev(X)
        order = np.argsort(fit, kind="stable")
        X = X[order]
        fit = fit[order]
        if fit[0] < best_f:
            best_x = X[0].copy()
            best_f = fit[0]
        ev.log_population(X)
        t += 1
