"""Practitioner rules used as reference points in the applications.

DPS (development-pathway scheduling)
  uniform_curriculum   every student follows AC -> LR -> FP -> II; seats are filled
                       in random order and displaced students take coursework (AC)
  self_selected        term by term, each student asks for the activity with the
                       largest immediate readiness gain for themselves; seats are
                       filled first-come in random order
  coordinated_greedy   term by term, seats are given to the (student, activity)
                       pairs with the largest marginal gain of the cohort objective
VGPM (graduate-position matching)
  best_fit_assignment  linear assignment that maximises the separable score
                       (fit, preference, retention without peers, public value)
  preference_first     graduates in random order take their most preferred
                       position with a free seat (ties broken by fit)
  hardship_premium     best_fit_assignment with a bonus mu * g_q on remote
                       regions, mu chosen on a grid to maximise the full objective
All rules return a feasible assignment; evaluate() scores it with the model's own
objective, so every number is comparable with the optimisers' results.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import linear_sum_assignment

from fedo.problems.dps import ACTS, G, K, gini_rows
from fedo.problems.vgpm import sigmoid


# ------------------------------------------------------------------- DPS
def dps_evaluate(inst, A):
    """Score a feasible activity matrix A (N, T) with the DPS objective."""
    a, V = inst.simulate(A[None])
    short = np.linalg.norm(np.maximum(inst.req[None] - a, 0.0), axis=2)
    R = 1.0 - short / inst.gap0[None]
    J = R.mean(axis=1) + inst.p["lam_v"] * V.mean(axis=1) - inst.p["lam_g"] * gini_rows(R)
    return dict(J=float(J[0]), R=R[0], V=V[0], A=A)


def _fill_seats(inst, wanted, order, t):
    """wanted (N,) activity requests in term t; seats in `order`; overflow -> AC."""
    out = np.zeros_like(wanted)
    used = np.zeros(K, int)
    for i in order:
        k = wanted[i]
        if k == 5 and t < inst.p["ii_first_term"]:
            k = 0
        if k == 0 or used[k] < inst.cap[k]:
            out[i] = k
            used[k] += k != 0
        else:
            out[i] = 0
    return out


def uniform_curriculum(inst, seed=0):
    rng = np.random.default_rng(seed)
    plan = [0, 1, 2, 5]
    A = np.zeros((inst.N, inst.T), int)
    for t in range(inst.T):
        A[:, t] = _fill_seats(inst, np.full(inst.N, plan[t % len(plan)]), rng.permutation(inst.N), t)
    return dps_evaluate(inst, A)


def _gain(inst, a, prev, k, i):
    """Immediate readiness gain of student i taking activity k (same dynamics as DPS)."""
    from fedo.problems.dps import PRACTICE, THEORY
    m = 1.0
    if prev >= 0:
        if (THEORY[prev] and PRACTICE[k]) or (PRACTICE[prev] and k == 1):
            m = 1.0 + inst.p["zeta"]
        if prev == k:
            m *= inst.p["rho_rep"]
    if k == 1 and a[0] < inst.p["pk_min"]:
        m *= 0.5
    a_new = a + inst.u[i, k] * m * G[k] * (1.0 - a)
    s_old = np.linalg.norm(np.maximum(inst.req[i] - a, 0.0))
    s_new = np.linalg.norm(np.maximum(inst.req[i] - a_new, 0.0))
    return (s_old - s_new) / inst.gap0[i], a_new


def self_selected(inst, seed=0):
    rng = np.random.default_rng(seed)
    A = np.zeros((inst.N, inst.T), int)
    a = inst.a0.copy()
    prev = np.full(inst.N, -1)
    for t in range(inst.T):
        wanted = np.zeros(inst.N, int)
        for i in range(inst.N):
            ks = [k for k in range(K) if not (k == 5 and t < inst.p["ii_first_term"])]
            wanted[i] = max(ks, key=lambda k: _gain(inst, a[i], prev[i], k, i)[0])
        A[:, t] = _fill_seats(inst, wanted, rng.permutation(inst.N), t)
        for i in range(inst.N):
            a[i] = _gain(inst, a[i], prev[i], A[i, t], i)[1]
        prev = A[:, t].copy()
    return dps_evaluate(inst, A)


def coordinated_greedy(inst, seed=0):
    """Myopic planner: each term, give seats to the largest marginal readiness gains,
    weighting students by their remaining gap (equity-aware), social value included."""
    from fedo.problems.dps import SOCIAL
    A = np.zeros((inst.N, inst.T), int)
    a = inst.a0.copy()
    prev = np.full(inst.N, -1)
    for t in range(inst.T):
        cand = []
        for i in range(inst.N):
            base = _gain(inst, a[i], prev[i], 0, i)[0]
            for k in range(1, K):
                if k == 5 and t < inst.p["ii_first_term"]:
                    continue
                g = _gain(inst, a[i], prev[i], k, i)[0] - base
                g += inst.p["lam_v"] * SOCIAL[k] * (0.5 + 0.5 * a[i, 3]) / inst.T
                cand.append((g, i, k))
        cand.sort(reverse=True)
        used = np.zeros(K, int)
        given = np.zeros(inst.N, bool)
        choice = np.zeros(inst.N, int)
        for g, i, k in cand:
            if g <= 0:
                break
            if given[i] or used[k] >= inst.cap[k]:
                continue
            choice[i] = k; given[i] = True; used[k] += 1
        A[:, t] = choice
        for i in range(inst.N):
            a[i] = _gain(inst, a[i], prev[i], A[i, t], i)[1]
        prev = A[:, t].copy()
    return dps_evaluate(inst, A)


# ------------------------------------------------------------------ VGPM
def vgpm_evaluate(inst, x):
    """Score a feasible assignment x (N,) with the VGPM objective."""
    x = np.asarray(x)[None]
    ii = np.arange(inst.N)[None]
    F, P = inst.F[ii, x], inst.P[ii, x]
    q = inst.region[x]
    nq = np.bincount(q[0], minlength=inst.Q)[None]
    peer = np.minimum(1.0, (np.take_along_axis(nq, q, axis=1) - 1) / 2.0)
    rho = sigmoid(inst.logit0[ii, x] + inst.p["b5"] * inst.G[x] * peer)
    V = rho * F * inst.value[x]
    U = rho * P
    phi = nq[:, inst.active] / inst.region_seats[None, inst.active]
    E = 1.0 - gini_rows(phi)
    J = (inst.p["w_v"] * V + inst.p["w_u"] * U).mean(axis=1) + inst.p["w_e"] * E
    return dict(J=float(J[0]), x=x[0], rho=rho[0], V=V[0], U=U[0], E=float(E[0]), phi=phi[0], nq=nq[0])


def _assign(inst, score):
    slots = np.repeat(np.arange(inst.M), inst.cap)
    r, c = linear_sum_assignment(-score[:, slots])
    x = np.empty(inst.N, int)
    x[r] = slots[c]
    return x


def best_fit_assignment(inst, seed=0):
    return vgpm_evaluate(inst, _assign(inst, inst.static))


def preference_first(inst, seed=0):
    rng = np.random.default_rng(seed)
    free = inst.cap.copy()
    x = np.full(inst.N, -1)
    for i in rng.permutation(inst.N):
        key = inst.P[i] + 1e-3 * inst.F[i]
        for j in np.argsort(-key, kind="stable"):
            if free[j] > 0:
                x[i] = j; free[j] -= 1
                break
    return vgpm_evaluate(inst, x)


def hardship_premium(inst, seed=0, grid=np.linspace(0.0, 0.5, 26)):
    best = None
    for mu in grid:
        r = vgpm_evaluate(inst, _assign(inst, inst.static + mu * inst.G[None, :]))
        r["mu"] = float(mu)
        if best is None or r["J"] > best["J"]:
            best = r
    return best


def menu_first_come(inst, seed=0):
    """DPS: every student asks for the top pathway of their own menu; students are served
    in random order and pass to their next menu entry when a seat is full."""
    rng = np.random.default_rng(seed)
    z = ((0 - inst.rot) % inst.L) + rng.random(inst.N) * 0.999
    A = inst.decode(z[None])[0]
    return dps_evaluate(inst, A)
