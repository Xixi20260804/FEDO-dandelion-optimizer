"""E15: generator parameters and unvaried coefficients of the two planning models, one at a time.

The study classes in _work/code/fedo/problems (dps.py, vgpm.py) are not changed. The two subclasses below repeat
their constructors line by line, with the same random-number calls in the same order, and expose as arguments the
constants that the originals hard-code. With every E15 argument at its default the instance is bit-for-bit the
original one (proof: rev1/code/e15_identity.py, output rev1/results/E15/identity_check.txt).

DPS (DPSE15), defaults in brackets:
  rho_rep [0.70], pk_min [0.45]  native arguments of DPSInstance (repetition factor, prerequisite a_min)
  lr_pen [0.5]       factor of the laboratory-research gain when PK < pk_min (hard-coded 0.5 in dps.py)
  g_scale [1.0]      all gains g_k (matrix G of dps.py) multiplied by g_scale
  u_half [0.3]       learning efficiencies U(1 - u_half, 1 + u_half) (same uniform draws, rescaled)
  cross_p [0.30]     probability of a non-forestry entrant (same uniform draws, other threshold)
  goal_ag [0.50]     destination share of public agency / forest farm; the other three shares keep their ratios
                     (same uniform draws through Generator.choice)
  seat_scale [1.0]   seat shares of LR, FP, TE, IE, II multiplied by seat_scale (seats rounded up; AC unlimited)
  req_c [1.0]        requirement profiles r' = min(1, 0.40 + req_c (r - 0.40)); 0.40 is the mean initial competence
VGPM (VGPME15):
  b0 [-0.5], b1 [2.0], b2 [1.0], b4 [3.0]   native arguments of VGPMInstance
  v_prem [1.0]       public-value weights v(s, g) = v(s, 0) + v_prem (v(s, g) - v(s, 0)) (premium of county and
                     remote posts over urban posts of the same sector)
  pub_bonus [0.15]   bonus added to the Dirichlet preference for public posts before normalisation
  seats_pg [1.15]    seats per graduate; the default positions are generated exactly as in vgpm.py, then seats are
                     removed (uniformly over seats) or positions added (same sector, region and size rules, with their
                     own requirement and salary noise) with a separate generator default_rng([seed, 15]), so that the
                     graduates and the default positions keep their draws
  post_ag [0.50]     share of public agency / forest farm posts among positions (the other three keep their ratios;
                     same uniform draws); the graduates' destination types keep the default shares
  remote_x [1.0]     number of remote regions = round(remote_x * Q / 3); the other regions are split equally into
                     urban and county (urban first); default: the thirds of vgpm.py
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.normpath(os.path.join(HERE, "..", "..", "code"))
for _p in (HERE, STUDY):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from fedo.problems import dps as D  # noqa: E402
from fedo.problems import vgpm as V  # noqa: E402
from fedo.problems.dps import C, K, GOALS  # noqa: E402

DPS_E15 = dict(lr_pen=0.5, g_scale=1.0, u_half=0.3, cross_p=0.30, goal_ag=0.50, seat_scale=1.0, req_c=1.0)
VGPM_E15 = dict(v_prem=1.0, pub_bonus=0.15, seats_pg=1.15, post_ag=0.50, remote_x=1.0)
A_MID = 0.40  # mean of the initial competences U(0.25, 0.55)


def share_with(base, s0):
    """Share vector with first entry s0; the others keep their ratios."""
    out = np.array(base, float).copy()
    out[0] = s0
    out[1:] = np.asarray(base, float)[1:] * (1.0 - s0) / float(np.sum(np.asarray(base, float)[1:]))
    return out


class DPSE15(D.DPSInstance):
    def __init__(self, n_students, seed, **kw):
        e = {k: kw.pop(k) for k in list(kw) if k in DPS_E15}
        self.e15 = dict(DPS_E15, **e)
        E = self.e15
        self.p = dict(D.DEFAULTS, **kw)
        rng = np.random.default_rng(seed)
        self.N, self.T = int(n_students), int(self.p["T"])
        N = self.N
        cross = rng.random(N) < (0.30 if E["cross_p"] == 0.30 else E["cross_p"])
        a0 = rng.uniform(0.25, 0.55, (N, C))
        a0[cross, 0] -= 0.10
        self.cross = cross
        self.a0 = np.clip(a0, 0.05, 0.95)
        gs = D.GOAL_SHARE if E["goal_ag"] == 0.50 else share_with(D.GOAL_SHARE, E["goal_ag"])
        self.goal_share = gs
        self.goal = rng.choice(4, size=N, p=gs)
        self.goals = GOALS if E["req_c"] == 1.0 else np.minimum(1.0, A_MID + E["req_c"] * (GOALS - A_MID))
        self.req = self.goals[self.goal]
        if E["u_half"] == 0.3:
            self.u = rng.uniform(0.7, 1.3, (N, K))
        else:
            self.u = rng.uniform(1.0 - E["u_half"], 1.0 + E["u_half"], (N, K))
        if E["seat_scale"] == 1.0:
            self.cap = np.where(np.isinf(D.SEAT_SHARE), N, np.ceil(D.SEAT_SHARE * N)).astype(int)
        else:  # rounding guard against products such as 0.075 * 80 = 6.000000000000001
            ss = D.SEAT_SHARE * E["seat_scale"]
            self.cap = np.where(np.isinf(ss), N, np.ceil(np.round(np.where(np.isinf(ss), 0.0, ss) * N, 9))).astype(int)
        self.Gm = D.G if E["g_scale"] == 1.0 else D.G * E["g_scale"]
        self.gap0 = np.maximum(np.linalg.norm(np.maximum(self.req - self.a0, 0.0), axis=1), 1e-6)
        self._build_menus()
        self.dim = N
        self.rot = (np.random.default_rng(seed + 7919).integers(self.L, size=N)
                    if self.p["rotate"] else np.zeros(N, int))

    def simulate(self, A):
        """dps.DPSInstance.simulate with the gains self.Gm and the prerequisite factor lr_pen."""
        n = A.shape[0]
        a = np.broadcast_to(self.a0, (n, self.N, C)).copy()
        V_ = np.zeros((n, self.N))
        prev = np.full((n, self.N), -1)
        ii = np.arange(self.N)[None, :]
        for t in range(self.T):
            k = A[:, :, t]
            m = np.ones((n, self.N))
            has_prev = prev >= 0
            pp = np.where(has_prev, prev, 0)
            syn = has_prev & ((D.THEORY[pp] & D.PRACTICE[k]) | (D.PRACTICE[pp] & (k == 1)))
            m = np.where(syn, 1.0 + self.p["zeta"], m)
            m = np.where(has_prev & (pp == k), m * self.p["rho_rep"], m)
            m = np.where((k == 1) & (a[:, :, 0] < self.p["pk_min"]), m * self.e15["lr_pen"], m)
            eff = self.u[ii, k] * m  # (n, N)
            V_ += D.SOCIAL[k] * (0.5 + 0.5 * a[:, :, 3])
            a = a + eff[:, :, None] * self.Gm[k] * (1.0 - a)
            prev = k
        return a, V_ / self.T


class VGPME15(V.VGPMInstance):
    def __init__(self, n_grad, n_regions, seed, competences=None, seed_rule=False, goal=None, **kw):
        e = {k: kw.pop(k) for k in list(kw) if k in VGPM_E15}
        self.e15 = dict(VGPM_E15, **e)
        E = self.e15
        self.p = dict(V.DEFAULTS, **kw)
        self.seed_rule = seed_rule
        rng = np.random.default_rng(seed)
        self._seed = int(seed)
        N = int(n_grad)
        self.N, self.Q = N, int(n_regions)
        # ---- graduates
        if competences is None:
            gen_goal = rng.choice(4, size=N, p=V.SECTOR_SHARE)
            a = GOALS[gen_goal] - 0.08 + rng.normal(0.0, 0.15, (N, C))
            competences = np.clip(a, 0.05, 0.98)
        self.a = np.asarray(competences, float)
        pref = rng.dirichlet(np.ones(4) * 1.2, size=N)
        pref[:, 0] += (0.15 if E["pub_bonus"] == 0.15 else E["pub_bonus"])
        if goal is not None:
            pref[np.arange(N), np.asarray(goal)] += 0.30
        self.pref = pref / pref.max(axis=1, keepdims=True)
        self.will = rng.beta(2.0, 3.0, N)
        self.expect = rng.uniform(0.45, 0.85, N)
        # ---- regions and positions
        if E["remote_x"] == 1.0:
            rem = np.array([0.0] * max(1, self.Q // 3) + [0.5] * max(1, self.Q // 3))
            rem = np.concatenate([rem, np.ones(self.Q - rem.size)])
        else:
            nr = int(round(E["remote_x"] * self.Q / 3.0))
            nu = (self.Q - nr) // 2
            rem = np.array([0.0] * nu + [0.5] * (self.Q - nr - nu) + [1.0] * nr)
        self.remote = rem
        ps = V.SECTOR_SHARE if E["post_ag"] == 0.50 else share_with(V.SECTOR_SHARE, E["post_ag"])
        self.post_share = ps
        seats_total = int(np.ceil(self.p["seat_ratio"] * N))
        pos_sector, pos_region, pos_cap = [], [], []
        seats = 0
        while seats < seats_total:
            s = rng.choice(4, p=ps)
            q = rng.choice(self.Q, p=self._region_weights(s))
            c = int(min(rng.integers(1, 4), seats_total - seats))
            pos_sector.append(s); pos_region.append(q); pos_cap.append(c)
            seats += c
        self.sector = np.array(pos_sector); self.region = np.array(pos_region)
        self.cap = np.array(pos_cap); self.M = self.sector.size
        g = self.remote[self.region]
        self.req = np.clip(GOALS[self.sector] + rng.normal(0.0, 0.06, (self.M, C)), 0.2, 0.95)
        self.salary = V.SECTOR_SAL[self.sector] - 0.12 * g + rng.normal(0.0, 0.04, self.M) \
            + self.p["remote_subsidy"] * g
        self.n_default_positions = self.M
        if E["seats_pg"] != 1.15:
            self._adjust_seats(E["seats_pg"], ps)
            g = self.remote[self.region]
        if E["v_prem"] == 1.0:
            self.value = np.array([V.VALUE[s][gg] for s, gg in zip(self.sector, g)])
        else:
            vp = E["v_prem"]
            self.value = np.array([V.VALUE[s][0.0] + vp * (V.VALUE[s][gg] - V.VALUE[s][0.0])
                                   for s, gg in zip(self.sector, g)])
        self.region_seats = np.bincount(self.region, weights=self.cap, minlength=self.Q)
        self.active = self.region_seats > 0
        self._precompute()

    def _adjust_seats(self, spg, ps):
        rng2 = np.random.default_rng([self._seed, 15])
        target = int(np.ceil(round(spg * self.N, 9)))
        cur = int(self.cap.sum())
        self.seats_removed = 0
        self.positions_added = 0
        if target < cur:
            owner = np.repeat(np.arange(self.M), self.cap)
            drop = rng2.choice(cur, size=cur - target, replace=False)
            cap = self.cap - np.bincount(owner[drop], minlength=self.M)
            keep = cap > 0
            self.seats_removed = cur - target
            self.kept_positions = np.flatnonzero(keep)
            self.sector, self.region, self.cap = self.sector[keep], self.region[keep], cap[keep]
            self.req, self.salary = self.req[keep], self.salary[keep]
        elif target > cur:
            ns, nq, nc = [], [], []
            seats = cur
            while seats < target:
                s = rng2.choice(4, p=ps)
                q = rng2.choice(self.Q, p=self._region_weights(s))
                c = int(min(rng2.integers(1, 4), target - seats))
                ns.append(s); nq.append(q); nc.append(c)
                seats += c
            ns, nq, nc = np.array(ns), np.array(nq), np.array(nc)
            g_new = self.remote[nq]
            req_new = np.clip(GOALS[ns] + rng2.normal(0.0, 0.06, (ns.size, C)), 0.2, 0.95)
            sal_new = V.SECTOR_SAL[ns] - 0.12 * g_new + rng2.normal(0.0, 0.04, ns.size) \
                + self.p["remote_subsidy"] * g_new
            self.positions_added = int(ns.size)
            self.sector = np.concatenate([self.sector, ns]); self.region = np.concatenate([self.region, nq])
            self.cap = np.concatenate([self.cap, nc])
            self.req = np.vstack([self.req, req_new]); self.salary = np.concatenate([self.salary, sal_new])
        self.M = self.sector.size


def make(pdef):
    """("dps_e15", name, n, seed, kw) or ("vgpm_e15", name, n, Q, seed, kw); kw a tuple of (key, value) pairs."""
    fam = pdef[0]
    if fam == "dps_e15":
        _, name, n, seed, kw = pdef
        return DPSE15(n, seed, **dict(kw)).problem(name)
    if fam == "vgpm_e15":
        _, name, n, Q, seed, kw = pdef
        return VGPME15(n, Q, seed, **dict(kw)).problem(name)
    raise ValueError(fam)


# ------------------------------------------------------------------ rules with the E15 coefficients
def _gain_e15(inst, a, prev, k, i):
    """baselines._gain with the instance's gains and prerequisite factor (identical at the defaults)."""
    from fedo.problems.dps import PRACTICE, THEORY
    m = 1.0
    if prev >= 0:
        if (THEORY[prev] and PRACTICE[k]) or (PRACTICE[prev] and k == 1):
            m = 1.0 + inst.p["zeta"]
        if prev == k:
            m *= inst.p["rho_rep"]
    if k == 1 and a[0] < inst.p["pk_min"]:
        m *= getattr(inst, "e15", {}).get("lr_pen", 0.5)
    Gm = getattr(inst, "Gm", D.G)
    a_new = a + inst.u[i, k] * m * Gm[k] * (1.0 - a)
    s_old = np.linalg.norm(np.maximum(inst.req[i] - a, 0.0))
    s_new = np.linalg.norm(np.maximum(inst.req[i] - a_new, 0.0))
    return (s_old - s_new) / inst.gap0[i], a_new


def dps_rules(inst):
    """The four DPS rules of Section 6.1.2; self_selected and coordinated_greedy plan with the instance's gains and
    prerequisite factor (baselines._gain replaced by _gain_e15 for the call; the original is restored)."""
    import time
    from fedo.problems import baselines as B
    out = {}
    orig = B._gain
    B._gain = _gain_e15
    try:
        for k in ["coordinated_greedy", "menu_first_come", "self_selected", "uniform_curriculum"]:
            t = time.perf_counter()
            r = getattr(B, k)(inst)
            out[k] = dict(J=float(r["J"]), seconds=time.perf_counter() - t)
    finally:
        B._gain = orig
    return out
