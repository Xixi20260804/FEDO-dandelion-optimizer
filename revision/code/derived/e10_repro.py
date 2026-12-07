# -*- coding: utf-8 -*-
"""E10 reproduction check detail: size of the differences between the E10 re-runs and the stored campaign
errors (same seeds) for every algorithm with mismatches. Reads rev1/results/E10/times.jsonl and the stored
30,000-FE campaign through analyse_rev.cec30. Prints a summary; writes nothing."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.normpath(os.path.join(HERE, '..', '..', 'code'))
sys.path.insert(0, CODE)
os.chdir(CODE)
import analyse_rev as A  # noqa: E402

rows = [json.loads(x) for x in open(os.path.join(A.RV, 'E10', 'times.jsonl'))]
cec = [r for r in rows if r['part'] == 'cec']
by = {}
for r in cec:
    e_st = A.cec30(r['spec'], r['f'], r['D'])[0][r['run'] - 1]
    e_new = float(A.S.floor(np.array([r['error']]))[0])
    rel = abs(e_new - e_st) / max(1.0, abs(e_st))
    by.setdefault(r['spec'], []).append((r['f'], r['D'], r['run'], e_st, e_new, rel))
for s, v in by.items():
    bad = [x for x in v if x[5] > 1e-9]
    if not bad:
        continue
    rels = np.array([x[5] for x in bad])
    better = sum(1 for x in bad if x[4] < x[3])
    print(f'{s}: {len(bad)}/{len(v)} differ; relative difference median {np.median(rels):.2e}, max {rels.max():.2e}; '
          f'new lower in {better}')
    fs = sorted({(x[0], x[1]) for x in bad})
    print('   function/D pairs:', fs[:40], '...' if len(fs) > 40 else '')
    for x in sorted(bad, key=lambda z: -z[5])[:5]:
        print(f'   F{x[0]} D={x[1]} run {x[2]}: stored {x[3]:.6g} new {x[4]:.6g} rel {x[5]:.2e}')
