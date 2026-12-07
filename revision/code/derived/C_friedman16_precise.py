# Group C helper (read only): Friedman chi2 and Iman-Davenport F of the 16 factorial variants with more
# decimals, from the same stored records as rev1/code/analyse_rev.py (sec_factorial).
import os
import sys

from scipy import stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.stdout.reconfigure(encoding='utf-8')
import analyse_rev as A  # noqa: E402
import revstats as S  # noqa: E402

combos = [(R, M, H, I) for R in (False, True) for M in (False, True) for H in (False, True) for I in (False, True)]
specs = [A.fr(*c) for c in combos]
M = A.mean_mat(lambda s, f, D: A.cec30(s, f, D), specs)
for di, D in enumerate(A.DIMS):
    fr = S.friedman(M[di])
    k, N = 16, 29
    ff = (N - 1) * fr['chi2'] / (N * (k - 1) - fr['chi2'])
    print(f"D={D}: chi2={fr['chi2']:.4f} p={fr['p']:.3e} F={ff:.4f} p_F={stats.f.sf(ff, k - 1, (k - 1) * (N - 1)):.3e} "
          f"CD={fr['cd']:.4f}")
