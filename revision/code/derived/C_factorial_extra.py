# Group C helper (read only): numbers for Section 5.3 that the read-out report_rev_fac_origin_e3.md does
# not print. Uses the same stored records and the same functions as rev1/code/analyse_rev.py (sec_factorial):
#   - Friedman chi2(15), Iman-Davenport F, p and Nemenyi CD of the 16 variants per dimension;
#   - unrounded mean ranks of FEDO (RMHI), R+H+I (R-HI) and M+H (-MH-) to check ties;
#   - FEDO vs M+H (-MH-): Wilcoxon signed-rank over functions on log10 mean errors (post hoc).
import os
import sys

import numpy as np
from scipy import stats

CODE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, CODE)
sys.stdout.reconfigure(encoding='utf-8')
import analyse_rev as A  # noqa: E402
import revstats as S  # noqa: E402

combos = [(R, M, H, I) for R in (False, True) for M in (False, True) for H in (False, True) for I in (False, True)]
specs = [A.fr(*c) for c in combos]
lab = ["".join("RMHI"[i] if c[i] else "-" for i in range(4)) for c in combos]
get = lambda s, f, D: A.cec30(s, f, D)  # noqa: E731
M = A.mean_mat(get, specs)  # (4, 29, 16)
for di, D in enumerate(A.DIMS):
    fr = S.friedman(M[di])
    k, N = 16, 29
    ff = (N - 1) * fr['chi2'] / (N * (k - 1) - fr['chi2'])
    pf = stats.f.sf(ff, k - 1, (k - 1) * (N - 1))
    mr = fr['mean_ranks']
    print(f"D={D}: chi2(15)={fr['chi2']:.1f} p={fr['p']:.2e} ID F(15,{(k-1)*(N-1)})={ff:.2f} p={pf:.2e} CD={fr['cd']:.2f}")
    for name in ('RMHI', 'R-HI', '-MH-', '--H-', '----'):
        print(f"   {name}: {mr[lab.index(name)]:.6f}")
ranks = np.array([[stats.rankdata(M[di, fi]) for fi in range(29)] for di in range(4)])
pooled = ranks.reshape(-1, 16).mean(axis=0)
allm = ranks.reshape(-1, 16)
frp = S.friedman(M.reshape(-1, 16))
print(f"pooled chi2(15)={frp['chi2']:.1f} CD(pooled, N=116)={S.nemenyi_cd(16, 116):.2f}")
print('pooled ranks', {lab[j]: round(float(pooled[j]), 4) for j in np.argsort(pooled)})

# FEDO vs M+H (-MH-), post hoc
ia, ib = lab.index('RMHI'), lab.index('-MH-')
for di, D in enumerate(A.DIMS):
    la, lb = np.log10(M[di, :, ia]), np.log10(M[di, :, ib])
    pv, nb, nw, md = S.over_functions(la, lb)
    w = {"+": 0, "=": 0, "-": 0}
    acc = []
    for f in A.FIDS:
        x, _, _ = A.cec30('fedo_final', f, D)
        y, _, _ = A.cec30(A.fr(False, True, True, False), f, D)
        w[S.signedrank_sign(x, y)[0]] += 1
        acc.append(S.a12(x, y))
    print(f"FEDO vs M+H D={D}: p={pv:.4f} ({nb}:{nw}) SR W/T/L {w['+']}/{w['=']}/{w['-']} mean A12={np.mean(acc):.3f}"
          f" rank gap={ranks[di, :, ia].mean() - ranks[di, :, ib].mean():+.2f}")
est, lo, hi = S.cluster_boot(lambda ii: (ranks[:, ii, ia] - ranks[:, ii, ib]).mean(), 29)
print(f"FEDO - M+H pooled rank diff {est:+.2f} [{lo:+.2f}, {hi:+.2f}]")
