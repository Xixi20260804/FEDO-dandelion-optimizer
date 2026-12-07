# -*- coding: utf-8 -*-
"""Every E10 number used in the revised text (time columns of Tables 6 and 9, the text and Section S7).

Reads (nothing is written except the output file given below):
  rev1/results/E10/times.jsonl, rev1/results/E10/exact_named.json (E10 records)
  rev1/results/summary/facts_rev_e10_time.json (read-out; cross-checked against the records)
  stored campaign records through rev1/code/analyse_rev.py (cec30, app_J) and rev1/results/exact/named/*.json
Output: rev1/draft/tmp/r4D_e10_numbers.txt and r4D_e10_numbers.json
usage: python -B r4D_e10_numbers.py
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.normpath(os.path.join(HERE, '..', '..', 'code'))
sys.path.insert(0, CODE)
os.chdir(CODE)
import analyse_rev as A  # noqa: E402

RV = A.RV
OUT_TXT = os.path.join(RV, 'summary', 'derived', 'r4D_e10_numbers.txt')
OUT_JSON = os.path.join(RV, 'summary', 'derived', 'r4D_e10_numbers.json')
L = []


def p(s=''):
    print(s)
    L.append(s)


rows = [json.loads(x) for x in open(os.path.join(RV, 'E10', 'times.jsonl'))]
facts = json.load(open(os.path.join(RV, 'summary', 'facts_rev_e10_time.json')))
cec = [r for r in rows if r['part'] == 'cec']
apps = [r for r in rows if r['part'] == 'apps']
p(f'records: {len(rows)} (cec {len(cec)}, apps {len(apps)})')

# ---------------------------------------------------------------- CEC2017 times and reproduction
specs = list(dict.fromkeys(r['spec'] for r in cec))
res = {}
p('\n## CEC2017 (seconds per run, mean over 29 functions x 3 runs = 87 runs per D)')
for s in specs:
    name = A.nm(s)
    t = {}
    for D in (30, 100):
        v = [r['seconds'] for r in cec if r['spec'] == s and r['D'] == D]
        assert len(v) == 87, (s, D, len(v))
        t[D] = float(np.mean(v))
        assert abs(t[D] - facts['e10_cec'][name][str(D)]) < 1e-12, (name, D)
    exact_same = tol_same = 0
    diff_D = []
    for r in cec:
        if r['spec'] != s:
            continue
        e_st = float(A.cec30(s, r['f'], r['D'])[0][r['run'] - 1])
        e_new = float(A.S.floor(np.array([r['error']]))[0])
        exact_same += e_new == e_st
        tol_same += abs(e_new - e_st) <= 1e-9 * max(1.0, abs(e_st))
        if e_new != e_st:
            diff_D.append(r['D'])
    res[name] = dict(t30=t[30], t100=t[100], exact=exact_same, tol=tol_same, n=174,
                     diff_D=sorted(set(diff_D)))
    p(f'{name:9s} D30 {t[30]:.4f} ({t[30]:.2f})  D100 {t[100]:.4f} ({t[100]:.2f})  '
      f'final errors equal to campaign: exactly {exact_same}/174, within 1e-9 {tol_same}/174; differing D {sorted(set(diff_D))}')

f30, f100 = res['FEDO']['t30'], res['FEDO']['t100']
d30, d100 = res['DO']['t30'], res['DO']['t100']
p(f'\nFEDO/DO ratio: D30 {f30 / d30:.3f}, D100 {f100 / d100:.3f}; difference D30 {f30 - d30:.4f} s, D100 {f100 - d100:.4f} s')
h30, h100 = res['HTG-only']['t30'], res['HTG-only']['t100']
p(f'HTG-only/DO: D30 {h30 / d30:.3f}, D100 {h100 / d100:.3f}; FEDO - HTG-only D30 {f30 - h30:.4f}, D100 {f100 - h100:.4f}')
for D in (30, 100):
    order = sorted(res, key=lambda k: -res[k][f't{D}'])
    p(f'order at D={D} (slowest first): ' + ', '.join(f"{k} {res[k][f't{D}']:.2f}" for k in order))
swarm = ['FEDO', 'DO', 'GWO', 'WOA', 'HHO', 'COA', 'SBOA', 'BKA', 'RBMO', 'CPO']
t9 = ['FEDO', 'DO', 'mDO', 'RWDO', 'L-SHADE', 'jSO', 'CMA-ES']
for D in (30, 100):
    p(f'Table 6 set, D={D}: fastest {min(swarm, key=lambda k: res[k][f"t{D}"])}, '
      f'slowest {max(swarm, key=lambda k: res[k][f"t{D}"])}')
    p(f'Table 9 set, D={D}: fastest {min(t9, key=lambda k: res[k][f"t{D}"])}, '
      f'slowest {max(t9, key=lambda k: res[k][f"t{D}"])}')
slow4 = ['CPO', 'BKA', 'CMA-ES', 'HHO']
p('slowest four at D30 range: %.2f to %.2f; at D100 %.2f to %.2f' % (
    min(res[k]['t30'] for k in slow4), max(res[k]['t30'] for k in slow4),
    min(res[k]['t100'] for k in slow4), max(res[k]['t100'] for k in slow4)))
others = [k for k in res if k not in slow4]
p('all other algorithms at most: D30 %.2f (%s), D100 %.2f (%s)' % (
    max(res[k]['t30'] for k in others), max(others, key=lambda k: res[k]['t30']),
    max(res[k]['t100'] for k in others), max(others, key=lambda k: res[k]['t100'])))
p('L-SHADE and jSO at most: %.2f' % max(res[k][f't{D}'] for k in ('L-SHADE', 'jSO') for D in (30, 100)))

# ---------------------------------------------------------------- applications
p('\n## Applications (seconds per run, mean of 3 runs per cell); final J compared with the campaign')
cells = list(dict.fromkeys(r['cell'] for r in apps))
aspecs = list(dict.fromkeys(r['spec'] for r in apps))
ares = {}
app_same = app_tot = 0
app_diff = []
for s in aspecs:
    name = A.nm(s)
    ares[name] = {}
    for c in cells:
        v = [r for r in apps if r['spec'] == s and r['cell'] == c]
        assert len(v) == 3
        m = float(np.mean([r['seconds'] for r in v]))
        assert abs(m - facts['e10_apps'][name][c]) < 1e-12
        ares[name][c] = m
        base, seeded = c.replace('-seeded', ''), c.endswith('-seeded')
        Jst = A.app_J(s, base, seeded)[0]
        for r in v:
            app_tot += 1
            same = float(r['J']) == float(Jst[r['run'] - 1])
            app_same += same
            if not same:
                app_diff.append((name, c, r['run'], float(Jst[r['run'] - 1]), float(r['J'])))
    p(f'{name:9s} ' + ' '.join(f'{ares[name][c]:.2f}' for c in cells))
p(f'application final J equal to the campaign (exact): {app_same}/{app_tot}')
for x in app_diff[:20]:
    p(f'   differs: {x}')
for c in cells:
    order = sorted(ares, key=lambda k: -ares[k][c])
    p(f'{c}: slowest {order[0]} {ares[order[0]][c]:.2f}, {order[1]} {ares[order[1]][c]:.2f}; '
      f'FEDO {ares["FEDO"][c]:.2f}, DO {ares["DO"][c]:.2f}; fastest {order[-1]} {ares[order[-1]][c]:.2f}')
fr = [ares['FEDO'][c] / ares['DO'][c] for c in cells]
p(f'FEDO/DO over the 12 cells: {min(fr):.3f} to {max(fr):.3f}')
p('FEDO range over cells: %.2f to %.2f' % (min(ares['FEDO'].values()), max(ares['FEDO'].values())))

# ---------------------------------------------------------------- exact and problem-specific methods
p('\n## Exact and problem-specific methods (E10 single process vs campaign rev1/results/exact/named)')
ex = json.load(open(os.path.join(RV, 'E10', 'exact_named.json')))
eres = {}
for k, v in ex.items():
    camp = json.load(open(os.path.join(RV, 'exact', 'named', f'{k}.json')))
    if k.startswith('DPS'):
        out = dict(prep=v['menu_build_seconds'], prep_c=camp['menu_build_seconds'])
        for rule in ('coordinated_greedy', 'menu_first_come', 'self_selected', 'uniform_curriculum'):
            out[rule] = (v[rule]['J'], v[rule]['seconds'], camp[rule]['J'], camp[rule]['seconds'])
            assert v[rule]['J'] == camp[rule]['J'], (k, rule)
        for w in ('milp_menu', 'milp_full'):
            if w in v:
                a, b = v[w], camp[w]
                out[w] = dict(lb=a['lb'], ub=a['ub'], sec=a['seconds'], status=a['linear_status'], all_opt=a['all_optimal'],
                              lb_c=b['lb'], ub_c=b['ub'], sec_c=b['seconds'], same_lb=a['lb'] == b['lb'],
                              same_ub=a['ub'] == b['ub'], gap=a['gap'])
        eres[k] = out
        p(f"{k}: prep {out['prep']:.3f} s (campaign {out['prep_c']:.3f}); rules (J equal to campaign) "
          + ', '.join(f"{r} {out[r][1]:.3f} s [{out[r][3]:.3f}]" for r in ('coordinated_greedy', 'menu_first_come',
                                                                          'self_selected', 'uniform_curriculum')))
        for w in ('milp_menu', 'milp_full'):
            if w in out:
                o = out[w]
                p(f"    {w}: J {o['lb']:.6f} UB {o['ub']:.6f} gap {o['gap']:.2e} status {o['status']} all_optimal {o['all_opt']} "
                  f"{o['sec']:.1f} s | campaign J {o['lb_c']:.6f} UB {o['ub_c']:.6f} {o['sec_c']:.1f} s | "
                  f"same J {o['same_lb']} same UB {o['same_ub']}")
    else:
        rc, lc = camp['rules_unrestricted'], camp['ls_unrestricted']
        out = dict(prep=v['list_build_seconds'], prep_c=camp['list_build_seconds'])
        for rule in ('best_fit', 'hardship_premium'):
            out[rule] = (v['rules'][rule]['J'], v['rules'][rule]['seconds'], rc[rule]['J'], rc[rule]['seconds'])
            assert v['rules'][rule]['J'] == rc[rule]['J'], (k, rule)
        out['ls'] = (v['ls']['J'], v['ls']['seconds'], lc['J'], lc['seconds'])
        line = (f"{k}: lists {out['prep']:.3f} s [{out['prep_c']:.3f}]; best_fit {out['best_fit'][1]:.4f} s "
                f"[{out['best_fit'][3]:.4f}]; premium {out['hardship_premium'][1]:.4f} s [{out['hardship_premium'][3]:.4f}]; "
                f"LS J {out['ls'][0]:.6f} {out['ls'][1]:.3f} s | campaign J {out['ls'][2]:.6f} {out['ls'][3]:.3f} s, "
                f"same J {out['ls'][0] == out['ls'][2]}")
        if 'milp' in v:
            a, b = v['milp'], camp['milp_unrestricted']
            out['milp'] = dict(lb=a['lb'], ub=a['ub'], sec=a['seconds'], all_opt=a['all_optimal'], lb_c=b['lb'],
                               ub_c=b['ub'], sec_c=b['seconds'], same_lb=a['lb'] == b['lb'], same_ub=a['ub'] == b['ub'])
            line += (f"; MILP J {a['lb']:.6f} UB {a['ub']:.6f} all_optimal {a['all_optimal']} {a['seconds']:.1f} s | "
                     f"campaign J {b['lb']:.6f} UB {b['ub']:.6f} {b['seconds']:.1f} s, same J {a['lb'] == b['lb']} "
                     f"same UB {a['ub'] == b['ub']}")
        eres[k] = out
        p(line)

json.dump(dict(cec=res, apps=ares, exact=eres), open(OUT_JSON, 'w'), indent=1)
open(OUT_TXT, 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print('wrote', OUT_TXT, OUT_JSON)
