# -*- coding: utf-8 -*-
"""Do the bit-level differences below a relative 1e-9 (jSO, L-SHADE, CMA-ES at D=100) have the
same cause as the large ones? Picks, for each of the three, the first two D=100 runs whose E10 final error differs
from the stored one at bit level but by less than a relative 1e-9, re-runs them with the default BLAS thread count
or with one thread, and compares exactly. Writes nothing.  usage: python -B r4D_threads_tiny.py default|one"""
import json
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

cases = []
for line in open(os.path.join(A.RV, 'E10', 'times.jsonl')):
    r = json.loads(line)
    if r['part'] != 'cec' or r['spec'] not in ('jso', 'lshade', 'cmaes') or r['D'] != 100:
        continue
    e_new = float(A.S.floor(np.array([r['error']]))[0])
    e_st = float(A.cec30(r['spec'], r['f'], r['D'])[0][r['run'] - 1])
    if e_new != e_st and abs(e_new - e_st) <= 1e-9 * max(1.0, abs(e_st)):
        if sum(1 for c in cases if c[0] == r['spec']) < 2:
            cases.append((r['spec'], r['f'], r['D'], r['run'], e_new))
for spec, f, D, r, e10 in cases:
    prob = revprob.make(('cec', f, D))
    name, params = RR.parse_spec(spec)
    mod = RR.module_of(name)
    err, curve, secs, bx = RR.run_one(mod, prob, BL.FES, BL.POP, BL.cec_seed(D, f, r), params, None)
    e_new = float(A.S.floor(np.array([float(err)]))[0])
    e_st = float(A.cec30(spec, f, D)[0][r - 1])
    print(f'{sys.argv[1]:8s} {spec:7s} F{f} D={D} run {r}: new {e_new!r} stored {e_st!r} E10 {e10!r} '
          f'== stored: {e_new == e_st}; == E10: {e_new == e10}', flush=True)
