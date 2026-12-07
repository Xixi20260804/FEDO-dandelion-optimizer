# -*- coding: utf-8 -*-
# Effect of IDS on the mean rank with and without the coordinate rewrite,
# per dimension and pooled, from the stored read-outs of the 2^4 factorial (E1).
#  (a) from facts_rev_fac_origin_e3.json: I main effect +/- RxI interaction (coding of Equation (26));
#  (b) directly from the 16 variant mean ranks in report_rev_fac_origin_e3.md (E1 table): mean rank of the
#      variants with I minus those without I, among the variants with R on (or off), averaged over M and H.
import json, os, re, sys
sys.stdout.reconfigure(encoding='utf-8')
S = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'results', 'summary', '')
f = json.load(open(S + 'facts_rev_fac_origin_e3.json', encoding='utf-8'))['factorial']['effects']
I = [float(x) for x in f['I']['per_dim']] + [f['I']['pooled']]
RI = [float(x) for x in f['RxI']['per_dim']] + [f['RxI']['pooled']]
cols = ['D=10', 'D=30', 'D=50', 'D=100', 'pooled']
print('(a) from effects: I, RxI, I with R (I+RxI), I without R (I-RxI)')
for c, i, ri in zip(cols, I, RI):
    print(f'  {c:7s} I={i:+.3f} RxI={ri:+.3f} with R={i + ri:+.3f} without R={i - ri:+.3f}')
md = open(S + 'report_rev_fac_origin_e3.md', encoding='utf-8').read()
sec = md.split('## E1.')[1].split('Main effects')[0]
ranks = {}
for line in sec.splitlines():
    m = re.match(r'\|\s*([-RMHI]{4})\s*\|(.*)\|\s*$', line)
    if m:
        ranks[m.group(1)] = [float(x) for x in m.group(2).split('|')]
assert len(ranks) == 16, len(ranks)
print('(b) from the 16 variant mean ranks: mean(I on) - mean(I off)')
for k, c in enumerate(cols):
    out = []
    for r_on in (True, False):
        on = [v[k] for lab, v in ranks.items() if (lab[0] == 'R') == r_on and lab[3] == 'I']
        off = [v[k] for lab, v in ranks.items() if (lab[0] == 'R') == r_on and lab[3] == '-']
        out.append(sum(on) / 4 - sum(off) / 4)
    print(f'  {c:7s} with R={out[0]:+.3f} without R={out[1]:+.3f}')
