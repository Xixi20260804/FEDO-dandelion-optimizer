"""Grey Wolf Optimizer (GWO).

Mirjalili, S.; Mirjalili, S.M.; Lewis, A. Grey Wolf Optimizer.
Advances in Engineering Software 2014, 69, 46-61. doi:10.1016/j.advengsoft.2013.12.007

Faithful port of the authors' official MATLAB code (GWO.m, "source codes version 1.0",
https://github.com/alimirjalili/GWO). Spec: _work/specs/gwo.md

Semantics kept from GWO.m
  * one main-loop iteration = clip -> evaluate all N wolves -> update alpha/beta/delta
    -> compute a -> move every wolf; the initial population is evaluated inside the
    first iteration, so a run of T iterations costs exactly T*N FEs;
  * alpha/beta/delta are persistent (never reset) and are updated with the official
    sequential if-chain, which does NOT demote the old alpha to beta (or beta to delta)
    when a better wolf is found;
  * A and C are drawn independently for every wolf, every dimension and every leader;
  * boundary rule: components outside [lb, ub] are set to the violated bound (clipping)
    immediately before evaluation.
Vectorisation: the position update of wolf i uses only its own old position and the three
(fixed) leaders, so updating all wolves at once is identical to the MATLAB double loop.
"""
import numpy as np

from fedo.core import init_uniform

DEFAULTS = dict(
    a_init=2.0,  # a decreases linearly from a_init to 0 (paper Sec. 3.2, GWO.m line "a=2-l*((2)/Max_iter)")
)


def optimise(ev, pop_size, rng, **params):
    unknown = set(params) - set(DEFAULTS)
    if unknown:
        raise TypeError(f"gwo: unknown parameter(s) {sorted(unknown)}")
    p = {**DEFAULTS, **params}
    a_init = float(p["a_init"])

    N, D = int(pop_size), ev.dim
    lb, ub = ev.lb, ev.ub
    # Schedule rule (constant N FEs per iteration, no separate initialisation FEs):
    T = max(1, ev.max_fes // N)

    X = init_uniform(rng, N, lb, ub)
    alpha_pos = np.zeros(D); alpha_f = np.inf
    beta_pos = np.zeros(D); beta_f = np.inf
    delta_pos = np.zeros(D); delta_f = np.inf

    l = 0  # loop counter, as in GWO.m
    while not ev.exhausted:
        X = np.clip(X, lb, ub)              # "Return back the search agents ..."
        fit = ev(X)
        ev.log_population(X)
        # Update Alpha, Beta, Delta: official sequential if-chain over the agents.
        for i, f in enumerate(fit.tolist()):
            if f < alpha_f:
                alpha_f = f; alpha_pos = X[i].copy()
            if f > alpha_f and f < beta_f:
                beta_f = f; beta_pos = X[i].copy()
            if f > alpha_f and f > beta_f and f < delta_f:
                delta_f = f; delta_pos = X[i].copy()
        if ev.exhausted:
            break

        a = a_init - min(l, T) * (a_init / T)   # a = 2 - l*(2/Max_iter)

        r = rng.random((6, N, D))
        A1 = 2.0 * a * r[0] - a; C1 = 2.0 * r[1]     # Eqs. (3.3)-(3.4)
        A2 = 2.0 * a * r[2] - a; C2 = 2.0 * r[3]
        A3 = 2.0 * a * r[4] - a; C3 = 2.0 * r[5]
        X1 = alpha_pos - A1 * np.abs(C1 * alpha_pos - X)   # Eqs. (3.5)-(3.6)
        X2 = beta_pos - A2 * np.abs(C2 * beta_pos - X)
        X3 = delta_pos - A3 * np.abs(C3 * delta_pos - X)
        X = (X1 + X2 + X3) / 3.0                           # Eq. (3.7)
        l += 1
