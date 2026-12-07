"""Dandelion Optimizer (DO), original algorithm.

Zhao, S.; Zhang, T.; Ma, S.; Chen, M. Dandelion Optimizer: A nature-inspired
metaheuristic algorithm for engineering applications. Engineering Applications
of Artificial Intelligence 2022, 114, 105075. doi:10.1016/j.engappai.2022.105075

Translated line by line from the authors' official MATLAB code (DO.m,
MathWorks File Exchange #114680, v1.0.4/1.0.5 text read from the GitHub
mirror Demas-George/Algorithms-matlab-python). See specs/do.md.

Semantics kept from DO.m
  * one iteration = rising -> clip -> descending -> clip -> landing -> clip
    -> evaluate the whole population once (N FEs);
  * the population is REPLACED by the landing offspring every iteration
    (no greedy selection); it is then sorted by fitness;
  * the elite (Best_position) is the best-so-far solution and is only
    replaced by a strictly better offspring;
  * alpha, k and the weather test randn()<1.5 are drawn once per iteration
    for the whole population; beta = randn(N, D) is drawn at the start of
    the iteration and used in the descending stage;
  * iteration counter t runs 2..T (t = 1 is the initial population), so
    T = 1 + floor((max_fes - N) / N) uses the budget exactly.
"""
from math import gamma, pi, sin

import numpy as np

from fedo.core import init_uniform


def _levy_matlab(rng, n, m, beta=1.5):
    """levy(n, m, beta) of DO.m (Mantegna; no 0.01 factor, as in the code)."""
    num = gamma(1 + beta) * sin(pi * beta / 2)
    den = gamma((1 + beta) / 2) * beta * 2 ** ((beta - 1) / 2)
    sigma_u = (num / den) ** (1 / beta)
    u = rng.normal(0.0, sigma_u, size=(n, m))
    v = rng.normal(0.0, 1.0, size=(n, m))
    return u / np.abs(v) ** (1 / beta)


def lognpdf01(x):
    """MATLAB lognpdf(x, 0, 1); returns 0 for x <= 0 (as MATLAB does)."""
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    pos = x > 0
    xp = x[pos]
    out[pos] = np.exp(-0.5 * np.log(xp) ** 2) / (xp * np.sqrt(2 * pi))
    return out


def schedule_T(max_fes, n_init, fes_per_iter):
    """Number of main-loop iterations allowed by the FE budget (rule 1)."""
    return max(1, (int(max_fes) - int(n_init)) // int(fes_per_iter))


def rising(rng, X, t, T, lb, ub):
    """Rising stage of DO.m (eqs. 5, 8, 10-12); returns (X1, alpha, beta).

    beta = randn(N, D) is drawn first, exactly as in DO.m, because the
    descending stage of the same iteration uses it.
    """
    N, D = X.shape
    beta = rng.standard_normal((N, D))
    alpha = rng.random() * ((1.0 / T ** 2) * t ** 2 - 2.0 / T * t + 1.0)   # eq. (8)
    a = 1.0 / (T ** 2 - 2 * T + 1)   # DO.m v1.0.4+: positive a (paper eq. 12)
    b = -2.0 * a
    c = 1.0 - a - b
    k = 1.0 - rng.random() * (c + a * t ** 2 + b * t)                       # eq. (11)
    if rng.standard_normal() < 1.5:
        lamb = np.abs(rng.standard_normal((N, D)))
        theta = (2.0 * rng.random(N) - 1.0) * pi
        row = 1.0 / np.exp(theta)
        vx = row * np.cos(theta)
        vy = row * np.sin(theta)
        NEW = rng.random((N, D)) * (ub - lb) + lb
        X1 = X + (alpha * vx * vy)[:, None] * lognpdf01(lamb) * (NEW - X)  # eq. (5)
    else:
        X1 = X * k                                                          # eq. (10)
    return np.clip(X1, lb, ub), alpha, beta


def descending(X, alpha, beta, lb, ub):
    """Descending stage of DO.m (eqs. 13-14)."""
    X_mean = X.sum(axis=0) / X.shape[0]                                     # eq. (14)
    X2 = X - beta * alpha * (X_mean - beta * alpha * X)                     # eq. (13)
    return np.clip(X2, lb, ub)


def landing(rng, X, elite, alpha, delta, lb, ub, levy_beta=1.5, levy_scale=1.0):
    """Landing stage of DO.m (eq. 15); DO uses delta = 2t/T."""
    N, D = X.shape
    step = levy_scale * _levy_matlab(rng, N, D, levy_beta)
    X3 = elite + step * alpha * (elite - X * delta)                          # eq. (15)
    return np.clip(X3, lb, ub)


def optimise(ev, pop_size, rng, levy_beta=1.5, levy_scale=1.0, **params):
    """Original DO. ``levy_scale=1.0`` reproduces DO.m (the paper's s = 0.01
    is not applied in the official code); keep the default for the study."""
    lb, ub = ev.lb, ev.ub
    N = int(pop_size)
    X = init_uniform(rng, N, lb, ub)
    fit = ev(X)
    order = np.argsort(fit, kind="stable")
    best_x = X[order[0]].copy()
    best_f = fit[order[0]]
    # DO.m: t = 2..Maxiteration, one population evaluation per iteration.
    T = 1 + schedule_T(ev.max_fes, N, N)
    t = 2
    while not ev.exhausted:
        tt = min(t, T)   # only reached if the budget is not a multiple of N
        X, alpha, beta = rising(rng, X, tt, T, lb, ub)
        X = descending(X, alpha, beta, lb, ub)
        X = landing(rng, X, best_x, alpha, 2.0 * tt / T, lb, ub, levy_beta, levy_scale)
        fit = ev(X)
        order = np.argsort(fit, kind="stable")
        X = X[order]
        fit = fit[order]
        if fit[0] < best_f:
            best_x = X[0].copy()
            best_f = fit[0]
        ev.log_population(X)
        t += 1
