"""Value-oriented graduate-position matching (VGPM).

N graduates are placed in M positions with seat capacities (total seats > N).
Position j has a sector (0 public forestry agency / forest farm, 1 forestry
enterprise, 2 research institute, 3 related industry), a region q with remoteness
g_q in {0, 0.5, 1}, a requirement profile r_j, a salary index sigma_j and a public
(ecological and social) value weight v_j.  Graduate i has competences a_i (the same
five competences as DPS), sector preferences pi_i, remote willingness w_i and a
salary expectation e_i.

For graduate i placed in position j (assignment x):
  fit        F_ij = 1 - ||(r_j - a_i)^+|| / ||r_j||
  preference P_ij = pi_{i, s_j} / max_s pi_{i, s}
  retention  rho_i = sigmoid(b0 + b1 F + b2 P - b3 (g_q - w_i)^+ - b4 (e_i - sigma_j)^+
                             + b5 g_q min(1, (n_q(x) - 1) / 2))
             where n_q(x) is the number of cohort graduates placed in region q
             (peer support against professional isolation, stronger in remote regions)
  realised public value V_i = rho_i F_ij v_j,  expected satisfaction U_i = rho_i P_ij
System term: regional equity E = 1 - Gini(phi), phi_q = filled seats / seats in region q.
Objective (maximised): J = mean_i (w_v V_i + w_u U_i) + w_e E.
The peer term and the equity term make J non-separable, so J is not a linear
assignment problem.

Encoding: z in [0, L)^N.  (floor(z_i) + rot_i) mod L selects a position from graduate
i's candidate list (its L best positions by the separable part of the score; rot_i is
an instance-specific random label rotation, so that no corner of the box decodes to
the separable-greedy assignment); graduates are placed
in decreasing order of the fractional part of z_i; a full position passes the
graduate to the next candidate in its list, and if the whole list is full to the best
free position overall.  The optimiser minimises f = -J.
"""
from __future__ import annotations

import numpy as np

from fedo.core import Problem
from fedo.problems.dps import C, GOALS, gini_rows

SECTOR_SHARE = np.array([0.50, 0.20, 0.15, 0.15])  # share of seats by sector
SECTOR_SAL = np.array([0.55, 0.70, 0.60, 0.75])  # salary index by sector (urban)
VALUE = {  # public value weight by (sector, remoteness)
    0: {0.0: 0.60, 0.5: 0.80, 1.0: 1.00},
    1: {0.0: 0.45, 0.5: 0.55, 1.0: 0.65},
    2: {0.0: 0.70, 0.5: 0.75, 1.0: 0.85},
    3: {0.0: 0.45, 0.5: 0.50, 1.0: 0.60},
}
DEFAULTS = dict(b0=-0.5, b1=2.0, b2=1.0, b3=2.5, b4=3.0, b5=1.0, w_v=0.5, w_u=0.5, w_e=0.5,
                L=10, seat_ratio=1.15, remote_subsidy=0.0, rotate=True)


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-x))


class VGPMInstance:
    def __init__(self, n_grad, n_regions, seed, competences=None, seed_rule=False, goal=None, **kw):
        self.p = dict(DEFAULTS, **kw)
        self.seed_rule = seed_rule
        rng = np.random.default_rng(seed)
        self._seed = int(seed)
        N = int(n_grad)
        self.N, self.Q = N, int(n_regions)
        # ---- graduates
        if competences is None:
            gen_goal = rng.choice(4, size=N, p=SECTOR_SHARE)
            a = GOALS[gen_goal] - 0.08 + rng.normal(0.0, 0.15, (N, C))
            competences = np.clip(a, 0.05, 0.98)
        self.a = np.asarray(competences, float)
        pref = rng.dirichlet(np.ones(4) * 1.2, size=N)
        pref[:, 0] += 0.15  # stated attraction of public posts (stability, welfare)
        if goal is not None:  # linked cohort (Section 6.3): the destination aimed at during study
            pref[np.arange(N), np.asarray(goal)] += 0.30
        self.pref = pref / pref.max(axis=1, keepdims=True)
        self.will = rng.beta(2.0, 3.0, N)  # willingness to work in remote areas
        self.expect = rng.uniform(0.45, 0.85, N)  # salary expectation (index)
        # ---- regions and positions
        rem = np.array([0.0] * max(1, self.Q // 3) + [0.5] * max(1, self.Q // 3))
        rem = np.concatenate([rem, np.ones(self.Q - rem.size)])
        self.remote = rem  # remoteness of each region
        seats_total = int(np.ceil(self.p["seat_ratio"] * N))
        pos_sector, pos_region, pos_cap = [], [], []
        seats = 0
        while seats < seats_total:
            s = rng.choice(4, p=SECTOR_SHARE)
            q = rng.choice(self.Q, p=self._region_weights(s))
            c = int(min(rng.integers(1, 4), seats_total - seats))
            pos_sector.append(s); pos_region.append(q); pos_cap.append(c)
            seats += c
        self.sector = np.array(pos_sector); self.region = np.array(pos_region)
        self.cap = np.array(pos_cap); self.M = self.sector.size
        g = self.remote[self.region]
        self.req = np.clip(GOALS[self.sector] + rng.normal(0.0, 0.06, (self.M, C)), 0.2, 0.95)
        self.salary = SECTOR_SAL[self.sector] - 0.12 * g + rng.normal(0.0, 0.04, self.M) \
            + self.p["remote_subsidy"] * g
        self.value = np.array([VALUE[s][gg] for s, gg in zip(self.sector, g)])
        self.region_seats = np.bincount(self.region, weights=self.cap, minlength=self.Q)
        self.active = self.region_seats > 0  # regions without any seat do not enter the equity term
        self._precompute()

    def _region_weights(self, sector):
        # public forestry posts (forest farms, county stations) lie mostly in remote or
        # county regions; the other sectors concentrate in urban regions
        if sector == 0:
            w = np.where(self.remote == 0.0, 1.0, np.where(self.remote == 0.5, 2.0, 3.0))
        else:
            w = np.where(self.remote == 0.0, 3.0, np.where(self.remote == 0.5, 1.5, 0.5))
        return w / w.sum()

    def _precompute(self):
        p = self.p
        short = np.maximum(self.req[None, :, :] - self.a[:, None, :], 0.0)
        self.F = 1.0 - np.linalg.norm(short, axis=2) / np.linalg.norm(self.req, axis=1)[None]
        self.P = self.pref[:, self.sector]
        g = self.remote[self.region]
        self.G = g
        self.logit0 = (p["b0"] + p["b1"] * self.F + p["b2"] * self.P
                       - p["b3"] * np.maximum(g[None] - self.will[:, None], 0.0)
                       - p["b4"] * np.maximum(self.expect[:, None] - self.salary[None], 0.0))
        rho0 = sigmoid(self.logit0)
        self.static = rho0 * (p["w_v"] * self.F * self.value[None] + p["w_u"] * self.P)
        L = min(int(p["L"]), self.M)
        self.cand = np.argsort(-self.static, axis=1, kind="stable")[:, :L]  # (N, L)
        self.L = L
        self.global_order = np.argsort(-self.static, axis=1, kind="stable")  # fallback order
        self.seed_z = None
        if getattr(self, "seed_rule", False):
            # rule-seeded variant: every graduate's list also holds the placement of the
            # best practitioner rule (hardship premium), which then seeds the population
            from fedo.problems.baselines import hardship_premium
            xr = hardship_premium(self)["x"]
            for g in range(self.N):
                if xr[g] not in self.cand[g]:
                    self.cand[g, -1] = xr[g]
            self._rule_x = xr
        # instance-specific rotation of candidate labels: no point of the box (in particular
        # the corner z = 0) decodes to the separable-greedy assignment
        self.rot = (np.random.default_rng(self._seed + 7919).integers(L, size=self.N)
                    if p["rotate"] else np.zeros(self.N, int))
        if getattr(self, "seed_rule", False):
            idx = np.array([int(np.where(self.cand[g] == self._rule_x[g])[0][0]) for g in range(self.N)])
            self.seed_z = ((idx - self.rot) % L) + 0.5  # any placement order is feasible
        self.dim = self.N

    # ------------------------------------------------------------- decoding
    def decode(self, Z):
        """Compiled decoder (identical to decode_ref)."""
        from fedo.problems._kernels import vgpm_decode
        Z = np.atleast_2d(Z)
        choice = (np.clip(np.floor(Z), 0, self.L - 1).astype(np.int64) + self.rot[None]) % self.L
        order = np.argsort(-(Z - np.floor(Z)), axis=1, kind="stable").astype(np.int64)
        return vgpm_decode(choice, order, self.cand.astype(np.int64), self.cap.astype(np.int64),
                           self.global_order.astype(np.int64))

    def decode_ref(self, Z):
        Z = np.atleast_2d(Z)
        n = Z.shape[0]
        choice = (np.clip(np.floor(Z), 0, self.L - 1).astype(int) + self.rot[None]) % self.L
        order = np.argsort(-(Z - np.floor(Z)), axis=1, kind="stable")  # placement order
        free = np.broadcast_to(self.cap, (n, self.M)).copy()
        assign = np.full((n, self.N), -1)
        rows = np.arange(n)
        offs = np.arange(self.L)
        for s in range(self.N):
            i = order[:, s]  # graduate placed at step s in each solution
            start = choice[rows, i]
            cl = self.cand[i]  # (n, L)
            seq = cl[rows[:, None], (start[:, None] + offs[None, :]) % self.L]  # cyclic from start
            ok = free[rows[:, None], seq] > 0
            has = ok.any(axis=1)
            first = np.argmax(ok, axis=1)
            j = np.where(has, seq[rows, first], -1)
            if (~has).any():  # whole list full: best free position overall
                for r in np.flatnonzero(~has):
                    go = self.global_order[i[r]]
                    j[r] = go[np.argmax(free[r, go] > 0)]
            assign[rows, i] = j
            free[rows, j] -= 1
        return assign

    def components(self, Z):
        x = self.decode(Z)
        n = x.shape[0]
        ii = np.arange(self.N)[None, :]
        F, P = self.F[ii, x], self.P[ii, x]
        q = self.region[x]
        flat = (q + self.Q * np.arange(n)[:, None]).ravel()
        nq = np.bincount(flat, minlength=n * self.Q).reshape(n, self.Q)  # graduates per region
        peer = np.minimum(1.0, (np.take_along_axis(nq, q, axis=1) - 1) / 2.0)
        logit = self.logit0[ii, x] + self.p["b5"] * self.G[x] * peer
        rho = sigmoid(logit)
        V = rho * F * self.value[x]
        U = rho * P
        phi = nq[:, self.active] / self.region_seats[None, self.active]
        E = 1.0 - gini_rows(phi)
        J = (self.p["w_v"] * V + self.p["w_u"] * U).mean(axis=1) + self.p["w_e"] * E
        return dict(x=x, F=F, P=P, rho=rho, V=V, U=U, phi=phi, E=E, J=J, nq=nq)

    def f(self, Z):
        return -self.components(Z)["J"]

    def problem(self, name):
        return Problem(name, self.dim, 0.0, float(self.L) - 1e-9, self.f, f_opt=0.0, meta={"instance": self})


def get_seeded_problem(name, **kw):
    n, q, seed = VGPM_INSTANCES[name]
    return VGPMInstance(n, q, seed, seed_rule=True, **kw).problem(name + "-seeded")


VGPM_INSTANCES = {"VGPM-1": (30, 6, 201), "VGPM-2": (60, 9, 202), "VGPM-3": (120, 12, 203), "VGPM-4": (200, 15, 204),
                  "VGPM-dev": (60, 9, 903)}  # VGPM-dev is used only during algorithm design


def get_problem(name, **kw):
    n, q, seed = VGPM_INSTANCES[name]
    return VGPMInstance(n, q, seed, **kw).problem(name)
