"""Red-billed Blue Magpie Optimizer (RBMO).

Fu, S.; Li, K.; Huang, H.; Ma, C.; Fan, Q.; Zhu, Y. Red-billed blue magpie optimizer:
a novel metaheuristic algorithm for 2D/3D UAV path planning and engineering design
problems. Artificial Intelligence Review 2024, 57(6), 134.
https://doi.org/10.1007/s10462-024-10716-3

Reconstructed from the paper (Eqs. 1-7) and the authors' MATLAB code
"RBMO.m, source codes demo version 1.0, Shengwei Fu" (see specs/rbmo.md).

Semantics kept from the official code
  * one iteration = search-for-food phase (Eqs. 3/4) on the whole population,
    boundary clipping, N evaluations, food storage (Eq. 7), then attacking-prey
    phase (Eqs. 5/6), clipping, N evaluations, food storage  -> 2N FEs/iteration;
  * inside each phase individuals are updated sequentially *in place*: the group
    means and X^{rs} seen by individual i already contain the (unclipped, not yet
    evaluated) new positions of individuals 1..i-1 of the same phase;
  * p ~ U{2..5}, q ~ U{10..n}, members drawn without replacement (randperm);
    X^{rs} = randperm(N)(1); Rand_2/Rand_3 are scalars, Randn_1/Randn_2 are
    1 x D vectors; epsilon = 0.5 selects the small-group or cluster equation;
  * X^food (best so far) is updated only from evaluations made inside the main
    loop (the official code does not take it from the initial population);
  * food storage keeps the old position only if it is strictly better.

Schedule: CF = (1 - t/T)^(2 t/T) with T = floor((max_fes - N) / (2N)); FE use per
iteration is constant (2N). Remaining FEs (< 2N) are spent in one further
iteration with t/T clamped to 1 (CF = 0), truncated by the evaluator.
"""
import numpy as np

from fedo.core import init_uniform


def _sequential_phase(X, rng, epsilon, mode, xfood=None, cf=None):
    """Apply Eqs. (3)/(4) (mode='search') or (5)/(6) (mode='attack') in place,
    individual by individual, exactly in the order of the official loop."""
    n, d = X.shape
    q_low = min(10, n)
    p_hi = min(5, n)
    # all random numbers of the phase are drawn up front (same distributions as
    # the per-individual MATLAB calls; only the consumption order differs)
    p = rng.integers(min(2, n), p_hi + 1, size=n)
    q = rng.integers(q_low, n + 1, size=n)
    perm_p = np.argsort(rng.random((n, n)), axis=1)   # randperm(N) per individual
    perm_q = np.argsort(rng.random((n, n)), axis=1)
    small = rng.random(n) < epsilon
    if mode == "search":
        rs = rng.integers(0, n, size=n)                # A = randperm(N); R1 = A(1)
        r = rng.random(n)                              # scalar Rand_2 / Rand_3
        for i in range(n):
            if small[i]:
                m = X[perm_p[i, :p[i]]].mean(axis=0)
            else:
                m = X[perm_q[i, :q[i]]].mean(axis=0)
            X[i] = X[i] + (m - X[rs[i]]) * r[i]
    else:
        g = rng.standard_normal((n, d))               # randn(1, D) per individual
        for i in range(n):
            if small[i]:
                m = X[perm_p[i, :p[i]]].mean(axis=0)
            else:
                m = X[perm_q[i, :q[i]]].mean(axis=0)
            X[i] = xfood + cf * (m - X[i]) * g[i]
    return X


def optimise(ev, pop_size, rng, epsilon=0.5, **params):
    n = int(pop_size)
    lb, ub = ev.lb, ev.ub
    d = ev.dim

    # initialisation (Eqs. 1-2); X_old and fitness_old as in the official code
    X = init_uniform(rng, n, lb, ub)
    fit_old = ev(X)
    X_old = X.copy()
    fes_init = ev.fes
    if ev.exhausted:
        return

    T = max(1, (ev.max_fes - fes_init) // (2 * n))   # constant 2N FEs per iteration
    xfood = np.zeros(d)
    best = np.inf

    def evaluate_and_store(X, X_old, fit_old, xfood, best):
        fit = ev(X)
        ib = int(np.argmin(fit))
        if fit[ib] < best:                            # strict '<', first index wins
            best = float(fit[ib])
            xfood = X[ib].copy()
        # food storage, Eq. (7): keep old only if strictly better
        keep_old = fit_old < fit
        X = np.where(keep_old[:, None], X_old, X)
        fit = np.where(keep_old, fit_old, fit)
        return X, X.copy(), fit.copy(), xfood, best

    t = 1
    while not ev.exhausted:
        # --- searching for food (exploration), Eqs. (3)-(4) ---
        X = _sequential_phase(X, rng, epsilon, "search")
        X = np.clip(X, lb, ub)
        X, X_old, fit_old, xfood, best = evaluate_and_store(X, X_old, fit_old, xfood, best)
        if ev.exhausted:
            break

        ratio = min(t, T) / T
        cf = (1.0 - ratio) ** (2.0 * ratio)

        # --- attacking prey (exploitation), Eqs. (5)-(6) ---
        X = _sequential_phase(X, rng, epsilon, "attack", xfood=xfood, cf=cf)
        X = np.clip(X, lb, ub)
        X, X_old, fit_old, xfood, best = evaluate_and_store(X, X_old, fit_old, xfood, best)
        ev.log_population(X)
        t += 1
