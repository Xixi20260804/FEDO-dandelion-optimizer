import sys, numpy as np
from scipy.optimize import linear_sum_assignment
from fedo.problems.vgpm import get_problem
from fedo.problems.dps import gini_rows
from fedo.core import run
import fedo.algorithms.fedo as F
name = sys.argv[1]; runs = int(sys.argv[2])
p = get_problem(name); inst = p.meta['instance']
rng = np.random.default_rng(0); c = inst.components(rng.uniform(0, inst.L, (100, inst.dim)))
print(name, 'N', inst.N, 'M', inst.M, 'seats', inst.cap.sum(), 'remote seats share', (inst.region_seats*(inst.remote==1)).sum()/inst.cap.sum())
print(' random: J %.4f E %.3f rho %.3f V %.3f U %.3f' % (c['J'].mean(), c['E'].mean(), c['rho'].mean(), c['V'].mean(), c['U'].mean()))
slots = np.repeat(np.arange(inst.M), inst.cap)
r_, c_ = linear_sum_assignment(-inst.static[:, slots]); x = np.empty(inst.N, int); x[r_] = slots[c_]
ii = np.arange(inst.N)
q = inst.region[x]; nq = np.bincount(q, minlength=inst.Q)
peer = np.minimum(1, (nq[q]-1)/2); rho = 1/(1+np.exp(-(inst.logit0[ii,x] + inst.p['b5']*inst.G[x]*peer)))
V = rho*inst.F[ii,x]*inst.value[x]; U = rho*inst.P[ii,x]; E = 1-gini_rows((nq/inst.region_seats)[None])[0]
print(' hungarian(static): J %.4f E %.3f rho %.3f' % ((inst.p['w_v']*V+inst.p['w_u']*U).mean()+inst.p['w_e']*E, E, rho.mean()))
for kw in [{}, dict(kernel=False, hubs=False, seedbank=False)]:
    js = [-run(F.optimise, p, 30000, 30, s, 'fedo', **kw).best_f for s in range(1, runs+1)]
    print(' ', kw or 'FEDO', 'J mean %.4f std %.4f' % (np.mean(js), np.std(js)))
