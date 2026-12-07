"""Conditional effect of IDS with and without
the rewrite, per dimension and pooled, from the factorial read-out
rev1/results/summary/facts_rev_fac_origin_e3.json.

With the coding of Equation (26): main effect I = mean of the two conditional
effects, R x I = half their difference, so
    effect of I with R on  = I + RxI
    effect of I with R off = I - RxI
A negative value lowers (improves) the mean rank.
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
FACTS = ROOT / "revision" / "results" / "summary" / "facts_rev_fac_origin_e3.json"

eff = json.loads(FACTS.read_text(encoding="utf-8"))["factorial"]["effects"]
I, RI = eff["I"], eff["RxI"]
dims = [10, 30, 50, 100]
print("D      I|R on    I|R off")
for d, i, ri in zip(dims, I["per_dim"], RI["per_dim"]):
    print(f"{d:<5} {i + ri:+9.4f} {i - ri:+9.4f}")
print(f"pooled {I['pooled'] + RI['pooled']:+9.4f} {I['pooled'] - RI['pooled']:+9.4f}")
