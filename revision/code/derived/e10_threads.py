# -*- coding: utf-8 -*-
"""Does the BLAS thread count explain the E10 mismatches? Re-run a few mismatching CMA-ES / L-SHADE cells with
the default thread count (as in the campaign) or with one thread (as in E10), and compare with the stored
campaign errors.  usage: python e10_threads.py default|one"""
import os
import sys

if sys.argv[1] == 'one':
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[v] = '1'
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.normpath(os.path.join(HERE, '..', '..', 'code'))
sys.path.insert(0, CODE)
os.chdir(CODE)
import revprob  # noqa: E402
import blocks as BL  # noqa: E402
import revrun as RR  # noqa: E402
import analyse_rev as A  # noqa: E402

CASES = [('cmaes', 19, 100, 1), ('cmaes', 1, 100, 3), ('cmaes', 6, 100, 2), ('lshade', 14, 100, 2),
         ('lshade', 20, 100, 3), ('cmaes', 1, 30, 1)]
for spec, f, D, r in CASES:
    prob = revprob.make(('cec', f, D))
    name, params = RR.parse_spec(spec)
    mod = RR.module_of(name)
    err, curve, secs, bx = RR.run_one(mod, prob, BL.FES, BL.POP, BL.cec_seed(D, f, r), params, None)
    e_new = float(A.S.floor(np.array([float(err)]))[0])
    e_st = A.cec30(spec, f, D)[0][r - 1]
    print(f'{sys.argv[1]:8s} {spec:7s} F{f} D={D} run {r}: stored {e_st:.10g} new {e_new:.10g} '
          f'same={abs(e_new - e_st) <= 1e-9 * max(1, abs(e_st))}', flush=True)
