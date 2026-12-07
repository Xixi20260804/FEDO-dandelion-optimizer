"""Values of opfunu and the official CEC2014 code at the opfunu optimum (validate_cec2014.json)."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
rows = json.load(open(os.path.normpath(os.path.join(HERE, "..", "..", "results", "cec2014_check",
                                                     "validate_cec2014.json")), encoding="utf-8"))
worst = 0.0
for r in rows:
    dc = abs(r["at_opt_C"] - 100.0 * r["f"])
    do = abs(r["at_opt_opfunu"] - 100.0 * r["f"])
    worst = max(worst, dc, do)
    if dc > 1e-9 or do > 1e-9:
        print("F%d D=%d  C %.12g  opfunu %.12g" % (r["f"], r["D"], r["at_opt_C"], r["at_opt_opfunu"]))
print("largest |value at optimum - 100 f| over both codes: %.3g" % worst)
