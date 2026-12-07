"""Group H2: summary of the CEC2014 implementation check for Section S2 (reads stored records only).

Input : rev1/results/cec2014_check/validate_cec2014.json (written by rev1/code/tests_rev/validate_cec2014.py)
Output: printed table per function: largest relative difference over D in {10,20,30,50,100},
        smallest one over D, and the values of both codes at the opfunu optimum.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, "..", "..", "results", "cec2014_check", "validate_cec2014.json"))
rows = json.load(open(SRC, encoding="utf-8"))

agree = []
print("F | min_rel over D | max_rel over D | at_opt C (D=10..100) | at_opt opfunu | bias")
for f in range(1, 31):
    rr = [r for r in rows if r["f"] == f]
    mx = max(r["max_rel"] for r in rr)
    mn = min(r["max_rel"] for r in rr)
    if mx < 1e-9:
        agree.append(f)
    print(f"F{f} | {mn:.1e} | {mx:.1e} | " + ", ".join(f"{r['at_opt_C']:.6g}" for r in sorted(rr, key=lambda r: r['D']))
          + " | " + ", ".join(f"{r['at_opt_opfunu']:.6g}" for r in sorted(rr, key=lambda r: r['D'])) + f" | {100*f}")
print("agree (<1e-9 at every D):", agree, len(agree))
ag = [r for r in rows if r["f"] in agree]
worst = max(ag, key=lambda r: r["max_rel"])
print("largest relative difference among agreeing functions: %.2e (F%d, D=%d)" % (worst["max_rel"], worst["f"], worst["D"]))
dif = [r for r in rows if r["f"] not in agree]
low = min(dif, key=lambda r: r["max_rel"])
print("smallest per-cell largest difference among differing functions: %.2e (F%d, D=%d)" % (low["max_rel"], low["f"], low["D"]))
