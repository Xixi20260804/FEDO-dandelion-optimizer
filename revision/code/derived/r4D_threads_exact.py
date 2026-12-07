# -*- coding: utf-8 -*-
"""Exact (bit-level) version of e10_threads.py. Re-runs the six cells of e10_threads.py with
the default BLAS thread count or with one thread and compares the final error EXACTLY (==) with the stored
campaign error and with the E10 record. Writes nothing.  usage: python -B r4D_threads_exact.py default|one"""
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

e10 = {}
for line in open(os.path.join(A.RV, 'E10', 'times.jsonl')):
    r = json.loads(line)
    if r['part'] == 'cec':
        e10[(r['spec'], r['f'], r['D'], r['run'])] = float(A.S.floor(np.array([r['error']]))[0])

CASES = [('cmaes', 19, 100, 1), ('cmaes', 1, 100, 3), ('cmaes', 6, 100, 2), ('lshade', 14, 100, 2),
         ('lshade', 20, 100, 3), ('cmaes', 1, 30, 1)]
for spec, f, D, r in CASES:
    prob = revprob.make(('cec', f, D))
    name, params = RR.parse_spec(spec)
    mod = RR.module_of(name)
    err, curve, secs, bx = RR.run_one(mod, prob, BL.FES, BL.POP, BL.cec_seed(D, f, r), params, None)
    e_new = float(A.S.floor(np.array([float(err)]))[0])
    e_st = float(A.cec30(spec, f, D)[0][r - 1])
    print(f'{sys.argv[1]:8s} {spec:7s} F{f} D={D} run {r}: new {e_new!r} stored {e_st!r} E10 {e10[(spec, f, D, r)]!r} '
          f'== stored: {e_new == e_st}; == E10: {e_new == e10[(spec, f, D, r)]}', flush=True)
