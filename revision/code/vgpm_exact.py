"""Problem-specific methods for value-oriented graduate-position matching.

1. batch_J(inst, X): the model's objective for many assignments at once (identical to baselines.vgpm_evaluate).
2. local_search(inst, x0): best-improvement relocation/swap search on the full objective (feasible moves only).
3. restricted_rules(inst): best-fit and hardship-premium assignments restricted to the candidate lists
   (pairs outside a list get a large penalty, so a list is left only when no feasible assignment exists inside).
4. VGPMMilp: exact mixed-integer formulation of the full coupled model.  The peer factor takes only three values
   (n_q = 1, 2, >= 3 graduates in a region), so retention of a graduate is one of three constants per position
   and region class; the regional Gini is linearised by pairwise differences of fill rates with an interval bound
   on the mean fill rate (as in exact_dps.py).  restrict=True limits every graduate to its candidate list.
"""
from __future__ import annotations

import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp

from fedo.problems.dps import gini_rows
from fedo.problems.vgpm import sigmoid


def batch_J(inst, X):
    X = np.atleast_2d(X)
    B = X.shape[0]
    ii = np.arange(inst.N)[None, :]
    F, P = inst.F[ii, X], inst.P[ii, X]
    q = inst.region[X]
    flat = (q + inst.Q * np.arange(B)[:, None]).ravel()
    nq = np.bincount(flat, minlength=B * inst.Q).reshape(B, inst.Q)
    peer = np.minimum(1.0, (np.take_along_axis(nq, q, axis=1) - 1) / 2.0)
    rho = sigmoid(inst.logit0[ii, X] + inst.p["b5"] * inst.G[X] * peer)
    V = rho * F * inst.value[X]
    U = rho * P
    phi = nq[:, inst.active] / inst.region_seats[None, inst.active]
    E = 1.0 - gini_rows(phi)
    return (inst.p["w_v"] * V + inst.p["w_u"] * U).mean(axis=1) + inst.p["w_e"] * E


def local_search(inst, x0, allowed=None, max_sweeps=10000):
    """Best-improvement search over (a) moving one graduate to a position with a free seat and (b) swapping the
    positions of two graduates.  allowed (N, M) bool restricts the positions a graduate may take."""
    t0 = time.perf_counter()
    x = np.array(x0, int)
    N, M = inst.N, inst.M
    J = float(batch_J(inst, x[None])[0])
    sweeps = 0
    iu, ju = np.triu_indices(N, 1)
    while sweeps < max_sweeps:
        sweeps += 1
        used = np.bincount(x, minlength=M)
        free = np.flatnonzero(used < inst.cap)
        # relocations
        gi, pj = np.meshgrid(np.arange(N), free, indexing="ij")
        gi, pj = gi.ravel(), pj.ravel()
        keep = pj != x[gi]
        if allowed is not None:
            keep &= allowed[gi, pj]
        gi, pj = gi[keep], pj[keep]
        best_gain, best = 1e-12, None
        for s in range(0, gi.size, 4000):
            Xb = np.repeat(x[None], min(4000, gi.size - s), axis=0)
            Xb[np.arange(Xb.shape[0]), gi[s:s + 4000]] = pj[s:s + 4000]
            v = batch_J(inst, Xb) - J
            k = int(np.argmax(v))
            if v[k] > best_gain:
                best_gain, best = v[k], ("m", gi[s + k], pj[s + k])
        # swaps
        diff = x[iu] != x[ju]
        a_, b_ = iu[diff], ju[diff]
        if allowed is not None:
            ok = allowed[a_, x[b_]] & allowed[b_, x[a_]]
            a_, b_ = a_[ok], b_[ok]
        for s in range(0, a_.size, 4000):
            m = min(4000, a_.size - s)
            Xb = np.repeat(x[None], m, axis=0)
            r = np.arange(m)
            Xb[r, a_[s:s + m]] = x[b_[s:s + m]]
            Xb[r, b_[s:s + m]] = x[a_[s:s + m]]
            v = batch_J(inst, Xb) - J
            k = int(np.argmax(v))
            if v[k] > best_gain:
                best_gain, best = v[k], ("s", a_[s + k], b_[s + k])
        if best is None:
            break
        if best[0] == "m":
            x[best[1]] = best[2]
        else:
            i, j = best[1], best[2]
            x[i], x[j] = x[j], x[i]
        J += best_gain
    J = float(batch_J(inst, x[None])[0])
    return dict(x=x, J=J, sweeps=sweeps, seconds=time.perf_counter() - t0)


def _assign(inst, score, allowed=None, penalty=1e3):
    slots = np.repeat(np.arange(inst.M), inst.cap)
    S = score[:, slots].copy()
    if allowed is not None:
        S = S - penalty * (~allowed[:, slots])
    r, c = linear_sum_assignment(-S)
    x = np.empty(inst.N, int)
    x[r] = slots[c]
    return x


def cand_mask(inst):
    A = np.zeros((inst.N, inst.M), bool)
    A[np.arange(inst.N)[:, None], inst.cand] = True
    return A


def rules(inst, restricted=False, grid=np.linspace(0.0, 0.5, 26)):
    """best-fit and hardship-premium assignments; restricted=True keeps graduates in their candidate lists."""
    allowed = cand_mask(inst) if restricted else None
    out = {}
    t0 = time.perf_counter()
    x = _assign(inst, inst.static, allowed)
    out["best_fit"] = dict(x=x, J=float(batch_J(inst, x[None])[0]), seconds=time.perf_counter() - t0)
    t0 = time.perf_counter()
    best = None
    for mu in grid:
        x = _assign(inst, inst.static + mu * inst.G[None, :], allowed)
        J = float(batch_J(inst, x[None])[0])
        if best is None or J > best["J"]:
            best = dict(x=x, J=J, mu=float(mu))
    best["seconds"] = time.perf_counter() - t0
    out["hardship_premium"] = best
    for k in out:
        xx = out[k]["x"]
        out[k]["outside_lists"] = int((~cand_mask(inst)[np.arange(inst.N), xx]).sum())
    return out


def upper_bound_simple(inst):
    """Peer factor at its maximum for every graduate and regional equity at 1."""
    p = inst.p
    rho_ub = sigmoid(inst.logit0 + p["b5"] * inst.G[None, :])
    S = rho_ub * (p["w_v"] * inst.F * inst.value[None] + p["w_u"] * inst.P)
    x = _assign(inst, S)
    return float(S[np.arange(inst.N), x].mean() + p["w_e"])


class VGPMMilp:
    CLASSES = (1, 2, 3)  # region holds 1, 2 or >= 3 graduates
    PEER = (0.0, 0.5, 1.0)

    def __init__(self, inst, restrict=False):
        t0 = time.perf_counter()
        self.inst = inst
        p = inst.p
        N, M, Q = inst.N, inst.M, inst.Q
        allowed = cand_mask(inst) if restrict else np.ones((N, M), bool)
        gi, pj = np.nonzero(allowed)  # admissible (graduate, position) pairs
        self.gi, self.pj = gi, pj
        nx = gi.size
        base = p["w_v"] * inst.F[gi, pj] * inst.value[pj] + p["w_u"] * inst.P[gi, pj]
        # z variables: one per pair and class; for urban positions (g = 0) the class does not matter -> 1 var
        g = inst.G[pj]
        zi, zc, zs = [], [], []
        for c, peer in zip(self.CLASSES, self.PEER):
            sel = np.flatnonzero(g > 0) if c > 1 else np.arange(nx)
            zi.append(sel); zc.append(np.full(sel.size, c))
            zs.append(sigmoid(inst.logit0[gi[sel], pj[sel]] + p["b5"] * g[sel] * peer) * base[sel] / N)
        self.zi, self.zc, self.zs = np.concatenate(zi), np.concatenate(zc), np.concatenate(zs)
        nz = self.zi.size
        act = np.flatnonzero(inst.active)
        self.act = act
        Qa = act.size
        iu, ju = np.triu_indices(Qa, 1)
        npair = iu.size
        # variable layout: x (nx) | z (nz) | y (Q*3) | d (npair)
        ox, oz, oy, od = 0, nx, nx + nz, nx + nz + 3 * Q
        nvar = od + npair
        self.layout = (ox, oz, oy, od, nvar)
        rows, cols, vals, lo, hi = [], [], [], [], []
        r = 0

        def add(rr, cc, vv):
            rows.append(np.asarray(rr)); cols.append(np.asarray(cc)); vals.append(np.asarray(vv, float))
        # each graduate exactly one position
        add(gi, ox + np.arange(nx), np.ones(nx)); lo += [1.0] * N; hi += [1.0] * N; r += N
        # capacities
        add(r + pj, ox + np.arange(nx), np.ones(nx)); lo += [-np.inf] * M; hi += list(map(float, inst.cap)); r += M
        # sum_c z_{ij,c} = x_ij  (urban pairs: one z)
        add(r + self.zi, oz + np.arange(nz), np.ones(nz)); add(r + np.arange(nx), ox + np.arange(nx), -np.ones(nx))
        lo += [0.0] * nx; hi += [0.0] * nx; r += nx
        # z_{ij,c} <= y_{q(j),c} for remote pairs (classes are meaningful only there)
        rem = np.flatnonzero(g[self.zi] > 0)
        qz = inst.region[pj[self.zi[rem]]]
        add(r + np.arange(rem.size), oz + rem, np.ones(rem.size))
        add(r + np.arange(rem.size), oy + 3 * qz + (self.zc[rem] - 1), -np.ones(rem.size))
        lo += [-np.inf] * rem.size; hi += [0.0] * rem.size; r += rem.size
        # region counts n_q and classes: sum_c y_qc <= 1; n_q >= sum_c lo_c y_qc; n_q <= y_q1 + 2 y_q2 + N y_q3
        qx = inst.region[pj]
        for q in range(Q):
            add([r] * 3, oy + 3 * q + np.arange(3), np.ones(3)); lo.append(-np.inf); hi.append(1.0); r += 1
            sel = np.flatnonzero(qx == q)
            add(np.full(sel.size, r), ox + sel, np.ones(sel.size)); add([r] * 3, oy + 3 * q + np.arange(3), [-1, -2, -3])
            lo.append(0.0); hi.append(np.inf); r += 1
            add(np.full(sel.size, r), ox + sel, np.ones(sel.size)); add([r] * 3, oy + 3 * q + np.arange(3), [-1, -2, -N])
            lo.append(-np.inf); hi.append(0.0); r += 1
        # fill rates phi_q = n_q / seats_q; pairwise |phi_q - phi_r| <= d
        def phi_terms(q):
            sel = np.flatnonzero(qx == q)
            return ox + sel, np.full(sel.size, 1.0 / inst.region_seats[q])
        for sgn in (1.0, -1.0):
            for k in range(npair):
                cq, vq = phi_terms(act[iu[k]])
                cr_, vr = phi_terms(act[ju[k]])
                add(np.full(cq.size + cr_.size + 1, r), np.concatenate([cq, cr_, [od + k]]),
                    np.concatenate([-sgn * vq, sgn * vr, [1.0]]))
                lo.append(0.0); hi.append(np.inf); r += 1
        # mean fill rate row (bounds per solve)
        cs, vs = [], []
        for q in act:
            c_, v_ = phi_terms(q); cs.append(c_); vs.append(v_ / Qa)
        add(np.full(sum(c.size for c in cs), r), np.concatenate(cs), np.concatenate(vs))
        lo.append(0.0); hi.append(np.inf); self.mu_row = r; r += 1
        self.A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(r, nvar))
        self.lo, self.hi = np.array(lo, float), np.array(hi, float)
        integ = np.zeros(nvar); integ[ox:oz] = 1; integ[oy:od] = 1
        self.integrality = integ
        ub = np.ones(nvar); ub[od:] = np.inf
        self.bounds = Bounds(np.zeros(nvar), ub)
        self.npair, self.Qa, self.nx, self.nz = npair, Qa, nx, nz
        self.prep_seconds = time.perf_counter() - t0

    def solve(self, time_limit=1800.0, per_milp=600.0, width=0.02, tol=1e-6, log=None, incumbent=None):
        t0 = time.perf_counter()
        inst, p = self.inst, self.inst.p
        ox, oz, oy, od, nvar = self.layout
        lb, best_x = -np.inf, None
        if incumbent is not None:
            best_x = np.array(incumbent, int); lb = float(batch_J(inst, best_x[None])[0])
        phi_max = inst.N / inst.region_seats[self.act].min()
        edges = list(np.arange(0.0, min(phi_max, 1.0) + 1e-12, width))
        if edges[-1] < 1.0:
            edges.append(1.0)
        todo = [(edges[i], edges[i + 1]) for i in range(len(edges) - 1)]
        ubs, n_milp, all_opt = {}, 0, True
        while todo and time.perf_counter() - t0 < time_limit:
            a, b = todo.pop(0)
            c = np.zeros(nvar)
            c[oz:oy] = -self.zs
            # J = sep + w_e (1 - Gini);  Gini = sum_{q<r} d / (Qa^2 mean) >= sum d / (Qa^2 b)
            c[od:] = p["w_e"] / (self.Qa ** 2 * max(b, 1e-9))
            lo, hi = self.lo.copy(), self.hi.copy()
            lo[self.mu_row], hi[self.mu_row] = a, b
            A = self.A
            if np.isfinite(lb):  # objective cut-off: only plans whose bound beats the incumbent are of interest
                A = sp.vstack([self.A, sp.csr_matrix(c[None])]).tocsr()
                lo = np.append(lo, -np.inf); hi = np.append(hi, -(lb - p["w_e"]) + tol)
            res = milp(c, constraints=LinearConstraint(A, lo, hi), integrality=self.integrality,
                       bounds=self.bounds, options=dict(time_limit=min(per_milp, max(1.0, time_limit - (time.perf_counter() - t0))),
                                                        disp=False, mip_rel_gap=1e-7))
            n_milp += 1
            if res.x is None and res.status == 2:
                ubs[(a, b)] = -np.inf
                continue
            if res.status == 0:
                U = -res.fun + p["w_e"]
            else:
                all_opt = False
                dual = getattr(res, "mip_dual_bound", None)
                U = (-dual + p["w_e"]) if dual is not None and np.isfinite(dual) else np.inf
            if res.x is not None:
                X = res.x[ox:oz].reshape(-1)
                x = np.full(inst.N, -1)
                on = X > 0.5
                x[self.gi[on]] = self.pj[on]
                if (x >= 0).all():
                    J = float(batch_J(inst, x[None])[0])
                    if J > lb:
                        lb, best_x = J, x
            ubs[(a, b)] = U
            if log:
                log(f"  phi in [{a:.4f},{b:.4f}] U={U:.6f} lb={lb:.6f} status={res.status} t={time.perf_counter()-t0:.0f}s")
            if U > lb + tol and (b - a) > 2e-4 and res.status == 0:
                m = 0.5 * (a + b)
                todo += [(a, m), (m, b)]
                ubs[(a, b)] = None
        leaf = [u for u in ubs.values() if u is not None]
        ub = max([lb] + [u for u in leaf if u > -np.inf])
        if todo:
            ub = np.inf
        return dict(lb=float(lb), ub=float(ub), gap=float(ub - lb), x=best_x, seconds=time.perf_counter() - t0,
                    prep_seconds=self.prep_seconds, n_milp=n_milp, all_optimal=bool(all_opt and not todo),
                    nvar=int(self.A.shape[1]), nrow=int(self.A.shape[0]))
