"""Development-pathway scheduling (DPS) for a cohort of forestry postgraduates.

Every student i takes one development activity per term t = 1..T:
  0 AC advanced coursework            (always available, no seat limit)
  1 LR laboratory research project    (mentor slots)
  2 FP field practice at forest farms (practice-base beds)
  3 TE technology extension / rural service
  4 IE innovation and entrepreneurship project
  5 II industry internship            (terms 3-4 only)
Competences (C = 5): PK professional knowledge, PS practical skill,
RI research and innovation, CE communication and extension, CN career network.

Growth per term (saturating, with the theory -> practice -> theory synergy):
  a <- a + u_ik * m * G_k * (1 - a)
  m = (1 + zeta) if the previous activity was theory (AC, LR) and the current one is
      practice (FP, TE, II), or the previous one was practice and the current one is LR;
  m = rho_rep if the activity repeats the previous term's activity;
  m *= 0.5 for LR when PK < pk_min (prerequisite not met).
Outcome:  readiness R_i = 1 - ||(r_goal - a_T)^+|| / ||(r_goal - a_0)^+|| (share of the initial gap closed),
          social value V_i = (1/T) sum_t s_k (0.5 + 0.5 CE_t),
Objective (maximised):  J = mean(R) + lam_v mean(V) - lam_g Gini(R).
Encoding (personalised pathway menus): every feasible whole-programme pathway is
simulated for each student without seat limits, and the student's menu keeps the L
pathways with the best individual outcome.  z in [0, L)^N; (floor(z_i) + rot_i) mod L
selects a pathway (rot_i is an instance-specific label rotation, so no corner of the
box is privileged), students are served in decreasing order of the fractional part of
z_i, a pathway that needs a full seat passes the student to the next menu entry, and
if no entry fits, the full-seat terms of the chosen pathway revert to coursework.
The optimiser minimises f = -J.
"""
from __future__ import annotations

import numpy as np

from fedo.core import Problem

ACTS = ["AC", "LR", "FP", "TE", "IE", "II"]
COMPS = ["PK", "PS", "RI", "CE", "CN"]
K, C = 6, 5
THEORY = np.array([1, 1, 0, 0, 0, 0], bool)
PRACTICE = np.array([0, 0, 1, 1, 0, 1], bool)

# per-term gain vectors G_k (rows: activities, cols: competences)
G = np.array([
    [0.30, 0.05, 0.08, 0.03, 0.02],  # AC
    [0.10, 0.05, 0.30, 0.05, 0.05],  # LR
    [0.05, 0.30, 0.05, 0.08, 0.08],  # FP
    [0.03, 0.12, 0.03, 0.30, 0.10],  # TE
    [0.03, 0.05, 0.15, 0.15, 0.15],  # IE
    [0.03, 0.12, 0.02, 0.08, 0.30],  # II
])
SOCIAL = np.array([0.0, 0.3, 0.5, 1.0, 0.4, 0.0])  # social value delivered per term
SEAT_SHARE = np.array([np.inf, 0.30, 0.30, 0.20, 0.15, 0.20])
# requirement profiles of the four destination types (public agency/forest farm,
# forestry enterprise, research institute, related industry)
GOALS = np.array([
    [0.70, 0.75, 0.45, 0.70, 0.50],
    [0.60, 0.70, 0.45, 0.55, 0.75],
    [0.80, 0.55, 0.85, 0.45, 0.45],
    [0.55, 0.65, 0.50, 0.60, 0.70],
])
GOAL_SHARE = np.array([0.50, 0.20, 0.15, 0.15])

DEFAULTS = dict(T=4, zeta=0.30, rho_rep=0.70, pk_min=0.45, lam_v=0.30, lam_g=0.50, ii_first_term=2,
                L=12, rotate=True)


def gini_rows(V):
    """Gini coefficient of every row of V (n, m), V >= 0."""
    n, m = V.shape
    s = np.sort(V, axis=1)
    idx = np.arange(1, m + 1)
    tot = s.sum(axis=1)
    g = (2.0 * (s * idx).sum(axis=1) / (m * np.maximum(tot, 1e-12))) - (m + 1.0) / m
    return np.where(tot > 0, g, 0.0)


class DPSInstance:
    def __init__(self, n_students, seed, **kw):
        self.p = dict(DEFAULTS, **kw)
        rng = np.random.default_rng(seed)
        self.N, self.T = int(n_students), int(self.p["T"])
        N = self.N
        cross = rng.random(N) < 0.30  # 30% enter from non-forestry undergraduate majors
        a0 = rng.uniform(0.25, 0.55, (N, C))
        a0[cross, 0] -= 0.10
        self.a0 = np.clip(a0, 0.05, 0.95)
        self.goal = rng.choice(4, size=N, p=GOAL_SHARE)
        self.req = GOALS[self.goal]
        self.u = rng.uniform(0.7, 1.3, (N, K))  # individual learning efficiency per activity
        self.cap = np.where(np.isinf(SEAT_SHARE), N, np.ceil(SEAT_SHARE * N)).astype(int)
        # initial competence gap to the destination profile (normaliser of readiness)
        self.gap0 = np.maximum(np.linalg.norm(np.maximum(self.req - self.a0, 0.0), axis=1), 1e-6)
        self._build_menus()
        self.dim = N
        # instance-specific rotation of menu labels (no corner of the box is privileged)
        self.rot = (np.random.default_rng(seed + 7919).integers(self.L, size=N)
                    if self.p["rotate"] else np.zeros(N, int))

    # ------------------------------------------------------- pathway menus
    def _build_menus(self):
        """Every feasible whole-programme pathway (II not before term ii_first_term) is
        simulated for every student without seat limits; each student's menu holds the
        L pathways with the best individual outcome R_i + lam_v V_i."""
        first = self.p["ii_first_term"]
        grids = [range(K - 1) if t < first else range(K) for t in range(self.T)]
        seqs = np.array(np.meshgrid(*grids, indexing="ij")).reshape(self.T, -1).T  # (S, T)
        A = np.broadcast_to(seqs[:, None, :], (seqs.shape[0], self.N, self.T))
        a, V = self.simulate(A)
        short = np.linalg.norm(np.maximum(self.req[None] - a, 0.0), axis=2)
        score = (1.0 - short / self.gap0[None]) + self.p["lam_v"] * V  # (S, N)
        L = int(self.p["L"])
        top = np.argsort(-score, axis=0, kind="stable")[:L]  # (L, N)
        self.menu = seqs[top].transpose(1, 0, 2)  # (N, L, T)
        self.menu_score = np.take_along_axis(score, top, axis=0).T  # (N, L)
        self.L = L

    # --------------------------------------------------------------- decoding
    def decode(self, Z):
        """Compiled decoder (identical to decode_ref)."""
        from fedo.problems._kernels import dps_decode
        Z = np.atleast_2d(Z)
        choice = (np.clip(np.floor(Z), 0, self.L - 1).astype(np.int64) + self.rot[None]) % self.L
        order = np.argsort(-(Z - np.floor(Z)), axis=1, kind="stable").astype(np.int64)
        return dps_decode(choice, order, self.menu.astype(np.int64), self.cap.astype(np.int64))

    def decode_ref(self, Z):
        """Z (n, N) -> feasible activity matrix A (n, N, T).
        (floor(z_i) + rot_i) mod L picks a pathway from student i's menu; students are
        served in decreasing order of the fractional part of z_i; a pathway that needs a
        full seat passes the student to the next pathway of the menu; if no pathway
        fits, the chosen one is kept and every full-seat term reverts to coursework."""
        Z = np.atleast_2d(Z)
        n = Z.shape[0]
        choice = (np.clip(np.floor(Z), 0, self.L - 1).astype(int) + self.rot[None]) % self.L
        order = np.argsort(-(Z - np.floor(Z)), axis=1, kind="stable")
        used = np.zeros((n, self.T, K), int)
        A = np.zeros((n, self.N, self.T), int)
        rows = np.arange(n)
        offs = np.arange(self.L)
        tt = np.arange(self.T)
        capT = np.broadcast_to(self.cap, (self.T, K))
        for s in range(self.N):
            i = order[:, s]
            idx = (choice[rows, i][:, None] + offs[None, :]) % self.L  # (n, L) cyclic
            cand = self.menu[i[:, None], idx]  # (n, L, T)
            free = used[rows[:, None, None], tt[None, None, :], cand] < capT[tt[None, None, :], cand]
            free |= cand == 0  # coursework has no seat limit
            fits = free.all(axis=2)  # (n, L)
            has = fits.any(axis=1)
            pick = np.where(has, np.argmax(fits, axis=1), 0)
            path = cand[rows, pick]  # (n, T)
            if (~has).any():
                ok = free[rows, pick]  # (n, T)
                path = np.where(ok, path, 0)
            A[rows, i] = path
            used[rows[:, None], tt[None, :], path] += 1
        return A

    def simulate(self, A):
        """A (n, N, T) -> competences (n, N, C), social value (n, N)."""
        n = A.shape[0]
        a = np.broadcast_to(self.a0, (n, self.N, C)).copy()
        V = np.zeros((n, self.N))
        prev = np.full((n, self.N), -1)
        ii = np.arange(self.N)[None, :]
        for t in range(self.T):
            k = A[:, :, t]
            m = np.ones((n, self.N))
            has_prev = prev >= 0
            pp = np.where(has_prev, prev, 0)
            syn = has_prev & ((THEORY[pp] & PRACTICE[k]) | (PRACTICE[pp] & (k == 1)))
            m = np.where(syn, 1.0 + self.p["zeta"], m)
            m = np.where(has_prev & (pp == k), m * self.p["rho_rep"], m)
            m = np.where((k == 1) & (a[:, :, 0] < self.p["pk_min"]), m * 0.5, m)
            eff = self.u[ii, k] * m  # (n, N)
            V += SOCIAL[k] * (0.5 + 0.5 * a[:, :, 3])
            a = a + eff[:, :, None] * G[k] * (1.0 - a)
            prev = k
        return a, V / self.T

    def components(self, Z):
        A = self.decode(np.atleast_2d(Z))
        a, V = self.simulate(A)
        short = np.linalg.norm(np.maximum(self.req[None] - a, 0.0), axis=2)
        R = 1.0 - short / self.gap0[None]
        J = R.mean(axis=1) + self.p["lam_v"] * V.mean(axis=1) - self.p["lam_g"] * gini_rows(R)
        return dict(A=A, a=a, R=R, V=V, J=J)

    def f(self, Z):
        return -self.components(Z)["J"]

    def problem(self, name):
        return Problem(name, self.dim, 0.0, float(self.L) - 1e-9, self.f, f_opt=0.0, meta={"instance": self})


DPS_INSTANCES = {"DPS-1": (20, 101), "DPS-2": (40, 102), "DPS-3": (80, 103), "DPS-4": (120, 104),
                 "DPS-dev": (40, 902)}  # DPS-dev is used only during algorithm design


def get_problem(name, **kw):
    n, seed = DPS_INSTANCES[name]
    return DPSInstance(n, seed, **kw).problem(name)
