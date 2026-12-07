"""Conditional effect of IDS with and without the rewrite, per dimension.

With the coding of the effects equation (E_XxY = (E_X^{Y on} - E_X^{Y off}) / 2 and E_X = (E_X^{Y on} + E_X^{Y off}) / 2),
E_I^{R on} = E_I + E_RxI and E_I^{R off} = E_I - E_RxI.
Source 1: unrounded effects in rev1/results/summary/facts_rev_fac_origin_e3.json (factorial/effects/I, RxI),
written by rev1/code/analyse_rev.py from the stored E1 and ablation records.
Source 2 (cross-check): the two-decimal mean ranks of the 16 variants in report_rev_fac_origin_e3.md, E1
(the values of Table 5): mean of the 4 variants with R and I minus the 4 with R and without I, and so on.
"""
import json, os, re, sys
sys.stdout.reconfigure(encoding="utf-8")
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "summary")
f = json.load(open(ROOT + "/facts_rev_fac_origin_e3.json", encoding="utf-8"))
E = f["factorial"]["effects"]
cols = ["D=10", "D=30", "D=50", "D=100"]
print("Source 1, unrounded effects (facts_rev_fac_origin_e3.json):")
for j, c in enumerate(cols):
    i, ri = E["I"]["per_dim"][j], E["RxI"]["per_dim"][j]
    print("  %-6s E_I = %+.4f  E_RxI = %+.4f  ->  IDS with R: %+.4f  without R: %+.4f" % (c, i, ri, i + ri, i - ri))
i, ri = E["I"]["pooled"], E["RxI"]["pooled"]
print("  pooled E_I = %+.4f  E_RxI = %+.4f  ->  IDS with R: %+.4f  without R: %+.4f" % (i, ri, i + ri, i - ri))

md = open(ROOT + "/report_rev_fac_origin_e3.md", encoding="utf-8").read()
sec = md.split("## E1.")[1].split("Main effects")[0]
ranks = {}
for line in sec.splitlines():
    m = re.match(r"^\| ([R-][M-][H-][I-]) \| ([^|]+)\| ([^|]+)\| ([^|]+)\| ([^|]+)\| ([^|]+)\|", line)
    if m:
        ranks[m.group(1)] = [float(m.group(k)) for k in range(2, 7)]
assert len(ranks) == 16, len(ranks)


def mean_of(pred, j):
    vals = [ranks[c][j] for c in ranks if pred(c)]
    assert len(vals) == 4
    return sum(vals) / len(vals)


print("Source 2, two-decimal ranks of the 16 variants (report_rev_fac_origin_e3.md, E1 = Table 5):")
for j, c in enumerate(cols + ["Pooled"]):
    e_ron = mean_of(lambda v: v[0] == "R" and v[3] == "I", j) - mean_of(lambda v: v[0] == "R" and v[3] == "-", j)
    e_roff = mean_of(lambda v: v[0] == "-" and v[3] == "I", j) - mean_of(lambda v: v[0] == "-" and v[3] == "-", j)
    print("  %-6s IDS with R: %+.3f  without R: %+.3f" % (c, e_ron, e_roff))
