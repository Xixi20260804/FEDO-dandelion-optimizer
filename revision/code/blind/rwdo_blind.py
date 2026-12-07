"""RWDO (RW-DO), blind second reading (rev1). Written from the paper only, before
the project's existing reconstruction (_work/code/fedo/algorithms/rwdo.py) was read.

Eker, E. Development of Random Walks Strategy-Based Dandelion Optimizer and Its
Application to Engineering Design Problems. IEEE Access 2025, 13, 56547-56575.
doi:10.1109/ACCESS.2025.3554505 (Section II, eqs. 2-16, Algorithm 1, Figure 1).

Reading implemented (defaults; summarised below)
  RWDO = DO + one change: the population mean of the descending stage is
  perturbed by the random-walk term of eq. (16) before it is used in eq. (13):
      x_mean <- x_mean + (W * sum_i x_i) * (0.5 - rand(1)),   W = 300,
  where sum_i x_i is the sum of the N rising-stage positions (the printed
  "sum_{i=1}^N X_N" is read as sum_{i=1}^N X_i) and rand(1) is one scalar per
  iteration. Everything else is DO as in DO.m (fedo.algorithms.do): Brownian
  beta ~ N(0,1)^(N x D) in eq. (13), landing with delta = 2t/T and DO.m's Levy
  step, population replaced and sorted every iteration, best-so-far elite.
  FEs: N for the initial population, N per iteration (one evaluation of the
  landing population), as in DO.

Options switch the main ambiguities to their alternative readings:
  beta_linear      : beta_t = 2t/T in eq. (13), as printed in the RWDO paper
  rw_after_use     : literal Algorithm 1 / Figure 1 order (eq. 13, then eq. 16);
                     the perturbed mean is then never used, so RWDO == DO
  W                : random-walk weight (paper: 300)
  levy_scale       : 0.01 reproduces the paper's s = 0.01 (DO.m uses 1)
  n_iter           : fix the number of main iterations (paper protocol: 500)
"""
import numpy as np

from fedo.core import init_uniform
from fedo.algorithms.do import rising, landing


def optimise(ev, pop_size, rng, W=300.0, beta_linear=False, rw_after_use=False,
             levy_scale=1.0, n_iter=None, sort_init=True, **params):
    # sort_init=False was added in phase 2 only as a diagnostic: it leaves the
    # initial population unsorted (as DO.m does), which makes the per-seed random
    # streams line up with fedo.algorithms.rwdo. It does not change the algorithm.
    lb, ub = ev.lb, ev.ub
    N = int(pop_size)
    X = init_uniform(rng, N, lb, ub)                       # eq. (3)
    fit = ev(X)
    order = np.argsort(fit, kind="stable")
    E, fE = X[order[0]].copy(), float(fit[order[0]])      # eqs. (4)-(5)
    if sort_init:
        X, fit = X[order], fit[order]
    if n_iter is None:
        n_iter = max(1, (ev.max_fes - N) // N)
    T = 1 + int(n_iter)                                     # DO.m: t = 2..T
    t = 2
    while not ev.exhausted:
        tt = min(t, T)
        X1, alpha, beta = rising(rng, X, tt, T, lb, ub)     # eqs. (6)-(12)
        if beta_linear:
            beta = 2.0 * tt / T                              # eq. (13) as printed
        Xmean = X1.sum(axis=0) / N                           # eq. (13)
        step = (W * X1.sum(axis=0)) * (0.5 - rng.random())  # eq. (16)
        if not rw_after_use:
            Xmean = Xmean + step
        X2 = np.clip(X1 - beta * alpha * (Xmean - beta * alpha * X1), lb, ub)  # eq. (13)
        X3 = landing(rng, X2, E, alpha, 2.0 * tt / T, lb, ub, 1.5, levy_scale)  # eq. (14)
        fit = ev(X3)
        order = np.argsort(fit, kind="stable")
        X, fit = X3[order], fit[order]
        if fit[0] < fE:
            E, fE = X[0].copy(), float(fit[0])
        ev.log_population(X)
        t += 1
