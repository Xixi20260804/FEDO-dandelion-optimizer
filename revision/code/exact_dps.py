"""Exact solution / upper bound for development-pathway scheduling.

With the pathway of every student fixed, readiness R_i and social value V_i depend on that pathway alone, so the
model is an assignment of one pathway per student under per-term seat limits:
    max  mu + lam_v * mean(V) - lam_g * sum_{i<j} |R_i - R_j| / (n^2 mu),   mu = mean(R)
The pairwise absolute differences are linearised exactly (d_ij >= +-(R_i - R_j), minimised).  The only nonlinear
part is the factor 1/mu of the Gini term; it is handled by an interval bound: on mu in [a, b],
    J <= mu + lam_v mean(V) - lam_g D / (n^2 b),
a mixed-integer linear programme (HiGHS through scipy.optimize.milp).  Intervals are refined until the best
upper bound and the best feasible value (scored by the model itself) agree to `tol`, or the time limit is reached.

Pathway sets
  'menu' : the L pathways of every student's menu (the set the optimisers' decoder addresses);
  'full' : all feasible whole-programme pathways (900 by default), i.e. the scheduling model without the menu
           restriction of the encoding.
"""
from __future__ import annotations

import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp

K_ACT = 6


def pathway_sets(inst, which):
    """Returns seqs (n, P, T) int and the per-student outcomes R (n, P), V (n, P)."""
    T = inst.T
    if which == "menu":
        seqs = inst.menu.astype(int)  # (n, L, T)
    else:
        first = inst.p["ii_first_term"]
        grids = [range(K_ACT - 1) if t < first else range(K_ACT) for t in range(T)]
        allp = np.array(np.meshgrid(*grids, indexing="ij")).reshape(T, -1).T  # (S, T)
        seqs = np.broadcast_to(allp[None], (inst.N,) + allp.shape).copy()
    n, P, _ = seqs.shape
    A = seqs.transpose(1, 0, 2)  # (P, n, T): row p = every student on their p-th pathway
    a, V = inst.simulate(A)
    short = np.linalg.norm(np.maximum(inst.req[None] - a, 0.0), axis=2)
    R = 1.0 - short / inst.gap0[None]
    return seqs, R.T.copy(), V.T.copy()


class DPSMilp:
    def __init__(self, inst, which="menu"):
        t0 = time.perf_counter()
        self.inst = inst
        self.seqs, self.R, self.V = pathway_sets(inst, which)
        self.n, self.P, self.T = self.seqs.shape
        self.prep_seconds = time.perf_counter() - t0
        n, P = self.n, self.P
        self.nx = n * P
        iu, ju = np.triu_indices(n, 1)
        self.pairs = (iu, ju)
        self.npair = iu.size
        self.nvar = self.nx + n + self.npair  # x, R, d
        rows, cols, vals, lo, hi = [], [], [], [], []
        r = 0
        # (1) one pathway per student
        xi = np.arange(self.nx)
        rows.append(np.repeat(np.arange(n), P)); cols.append(xi); vals.append(np.ones(self.nx))
        lo += [1.0] * n; hi += [1.0] * n; r += n
        # (2) seats per term and activity (coursework unlimited)
        cap = inst.cap
        for t in range(self.T):
            act = self.seqs[:, :, t].ravel()
            for k in range(1, K_ACT):
                sel = np.flatnonzero(act == k)
                if sel.size == 0:
                    continue
                rows.append(np.full(sel.size, r)); cols.append(sel); vals.append(np.ones(sel.size))
                lo.append(-np.inf); hi.append(float(cap[k])); r += 1
        # (3) R_i - sum_p R_ip x_ip = 0
        rows.append(np.repeat(np.arange(n), P) + r); cols.append(xi); vals.append(-self.R.ravel())
        rows.append(np.arange(n) + r); cols.append(self.nx + np.arange(n)); vals.append(np.ones(n))
        lo += [0.0] * n; hi += [0.0] * n; r += n
        # (4) d_ij - R_i + R_j >= 0 and d_ij + R_i - R_j >= 0
        m = self.npair
        dcol = self.nx + n + np.arange(m)
        for sgn in (1.0, -1.0):
            rr = r + np.arange(m)
            rows += [rr, rr, rr]
            cols += [dcol, self.nx + iu, self.nx + ju]
            vals += [np.ones(m), np.full(m, -sgn), np.full(m, sgn)]
            lo += [0.0] * m; hi += [np.inf] * m; r += m
        # (5) mean readiness in [a, b] (bounds set per solve)
        rows.append(np.full(n, r)); cols.append(self.nx + np.arange(n)); vals.append(np.full(n, 1.0 / n))
        lo.append(0.0); hi.append(1.0); self.mu_row = r; r += 1
        self.A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                               shape=(r, self.nvar))
        self.lo, self.hi = np.array(lo, float), np.array(hi, float)
        self.integrality = np.zeros(self.nvar); self.integrality[:self.nx] = 1
        self.bounds = Bounds(np.zeros(self.nvar), np.ones(self.nvar))

    def _solve(self, c, a=0.0, b=1.0, time_limit=300.0, drop_pairs=False, cutoff=None):
        lo, hi = self.lo.copy(), self.hi.copy()
        lo[self.mu_row], hi[self.mu_row] = a, b
        A = self.A
        if cutoff is not None:  # c.v <= -cutoff: only plans whose bound beats the incumbent
            A = sp.vstack([A, sp.csr_matrix(c[None])]).tocsr()
            lo = np.append(lo, -np.inf); hi = np.append(hi, -cutoff)
        if drop_pairs:  # Gini term absent: d variables and pair rows are not needed
            keep = np.ones(A.shape[0], bool)
            keep[self.A.shape[0] - 1 - 2 * self.npair: self.A.shape[0] - 1] = False
            A = A[keep][:, : self.nx + self.n]
            lo, hi = lo[keep], hi[keep]
            c = c[: self.nx + self.n]
            integ = self.integrality[: self.nx + self.n]
            bnd = Bounds(np.zeros(self.nx + self.n), np.ones(self.nx + self.n))
        else:
            integ, bnd = self.integrality, self.bounds
        res = milp(c, constraints=LinearConstraint(A, lo, hi), integrality=integ, bounds=bnd,
                   options=dict(time_limit=time_limit, disp=False, mip_rel_gap=1e-7))
        return res

    def plan_of(self, xvec):
        X = xvec[: self.nx].reshape(self.n, self.P)
        pick = np.argmax(X, axis=1)
        return self.seqs[np.arange(self.n), pick]  # (n, T)

    def evaluate(self, A):
        from fedo.problems.baselines import dps_evaluate
        return dps_evaluate(self.inst, A)["J"]

    def _greedy(self, order, revert):
        cap = self.inst.cap
        used = np.zeros((self.T, K_ACT))
        score = self.R + self.inst.p["lam_v"] * self.V
        A = np.zeros((self.n, self.T), int)
        for i in order:
            for p in np.argsort(-score[i], kind="stable"):
                seq = self.seqs[i, p]
                if all(seq[t] == 0 or used[t, seq[t]] + 1 <= cap[seq[t]] for t in range(self.T)):
                    break
            else:
                if not revert:
                    return None
                seq = self.seqs[i, int(np.argmax(score[i]))].copy()  # as the decoder: full-seat terms -> coursework
                seq = np.array([s if s == 0 or used[t, s] + 1 <= cap[s] else 0 for t, s in enumerate(seq)])
            A[i] = seq
            for t in range(self.T):
                used[t, seq[t]] += 1
        return A

    def greedy_plan(self, tries=200):
        """A feasible plan, used only when the first MILP returns no plan in time. Students take, in turn, the
        available pathway of the set with the largest R + lam_v V (seat limits respected); orders tried: fewest
        pathways first, then random orders. If no order works, terms without a seat revert to coursework, which
        is feasible for the model but may lie outside the pathway set (flagged by self.greedy_source)."""
        limited = np.array([[np.all(self.seqs[i, :, t] != 0) for t in range(self.T)] for i in range(self.n)])
        flex = limited.sum(axis=1)
        rng = np.random.default_rng(0)
        orders = [np.argsort(-flex, kind="stable"), np.arange(self.n)] + [rng.permutation(self.n) for _ in range(tries)]
        for o in orders:
            A = self._greedy(o, revert=False)
            if A is not None:
                self.greedy_source = "greedy_in_set"
                return A
        self.greedy_source = "greedy_reverted"
        return self._greedy(np.arange(self.n), revert=True)

    def solve(self, tol=1e-6, width=0.01, time_limit=1800.0, per_milp=300.0, log=None, incumbent=None):
        """Interval refinement on mu. Returns dict with lb (best feasible J), ub, plan, timings.
        incumbent: optional feasible plan (n, T) of the same model (e.g. the menu optimum for the full set)."""
        t0 = time.perf_counter()
        n, lv, lg = self.n, self.inst.p["lam_v"], self.inst.p["lam_g"]
        cx = -(lv / n) * self.V.ravel()
        cR = np.full(n, -1.0 / n)
        # mu_max: maximal mean readiness (no Gini, no social value)
        c0 = np.concatenate([np.zeros(self.nx), cR, np.zeros(self.npair)])
        def bound(res):
            if res.status == 0:
                return -float(res.fun)
            dual = getattr(res, "mip_dual_bound", None)
            return -float(dual) if dual is not None and np.isfinite(dual) else np.inf
        r0 = self._solve(c0, time_limit=per_milp, drop_pairs=True)
        mu_max = min(1.0, bound(r0)) + 1e-9
        # a first feasible plan: no Gini term (linear part), scored exactly
        c1 = np.concatenate([cx, cR, np.zeros(self.npair)])
        r1 = self._solve(c1, time_limit=per_milp, drop_pairs=True)
        cands = []
        if r1.x is not None:
            cands.append(("linear_milp", self.plan_of(r1.x)))
        if incumbent is not None:
            cands.append(("incumbent", np.asarray(incumbent, int)))
        if not cands:
            G = self.greedy_plan()
            cands.append((self.greedy_source, G))
        scored = [(self.evaluate(A), src, A) for src, A in cands]
        lb, self.first_source, best_A = max(scored, key=lambda z: z[0])
        ub_lin = bound(r1)
        self.linear_optimal = bool(r0.status == 0 and r1.status == 0)
        vmax = float(self.V.max(axis=1).mean())
        mu_lo = max(0.0, lb - lv * vmax)  # J >= lb requires mu >= lb - lam_v * max mean V
        edges = list(np.arange(mu_lo, mu_max, width)) + [mu_max]
        todo = [(edges[i], edges[i + 1]) for i in range(len(edges) - 1)][::-1]  # high mean readiness first
        ubs = {}
        n_milp, all_opt = 2, True
        while todo and time.perf_counter() - t0 < time_limit:
            a, b = todo.pop(0)
            if b - a < 1e-12:
                continue
            c = np.concatenate([cx, cR, np.full(self.npair, lg / (n * n * b))])
            res = self._solve(c, a, b, time_limit=min(per_milp, max(1.0, time_limit - (time.perf_counter() - t0))),
                              cutoff=lb + tol)
            n_milp += 1
            if res.x is None and res.status != 0:
                if res.status == 2 or "infeasible" in str(res.message).lower():
                    ubs[(a, b)] = -np.inf  # no plan with mean readiness in [a, b]
                    continue
            if res.status == 0:
                U = -res.fun
            else:
                all_opt = False
                dual = getattr(res, "mip_dual_bound", None)
                U = -float(dual) if dual is not None and np.isfinite(dual) else np.inf
            if res.x is not None:
                A = self.plan_of(res.x)
                J = self.evaluate(A)
                if J > lb:
                    lb, best_A = J, A
            ubs[(a, b)] = U
            if log:
                log(f"  mu in [{a:.5f},{b:.5f}] U={U:.6f} lb={lb:.6f} status={res.status}")
            if U > lb + tol and (b - a) > 2e-4:
                m = 0.5 * (a + b)
                todo += [(a, m), (m, b)]
                ubs[(a, b)] = None  # replaced by its halves
        leaf = [u for u in ubs.values() if u is not None]
        ub = max([lb] + [u for u in leaf if np.isfinite(u) or u > 0])
        if todo:  # intervals left unexplored at the time limit: only the bound without the Gini term holds there
            ub = max(ub, ub_lin)
        ub = min(ub, ub_lin)  # the linear bound (Gini >= 0) always holds
        return dict(lb=float(lb), ub=float(ub), gap=float(ub - lb), ub_linear=float(ub_lin), mu_max=mu_max,
                    plan=best_A, seconds=time.perf_counter() - t0, prep_seconds=self.prep_seconds,
                    n_milp=n_milp, all_optimal=bool(all_opt and not todo), P=self.P,
                    first_plan=self.first_source, linear_status=int(r1.status))
