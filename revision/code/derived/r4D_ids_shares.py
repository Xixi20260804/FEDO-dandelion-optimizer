"""Check the clear-weather share against the worse-landing share in FEDO
(instrumented runs of Sections 3.2 and 5.5; _work/results/diag_instr; read only).

Definitions (from _work/code/experiments/diag_instrument.py and fedo/algorithms/fedo_final.py):
  worse(g)  = mean(f3 > f_parent) at generation g (strictly worse landing)
  clear(g)  = mean(clear) at generation g; under IDS clear = succ_prev = (f3 < f_parent) at g-1
  so clear(g) = 1 - worse(g-1) - ties(g-1), ties = landings exactly equal to the parent value.
Grid series (.npy, runs x 9 x 100 on the budget grid 0.01..1.00): row 2 = worse, row 6 = clear share.
Raw per-generation records (_raw.npz): columns fes/fes_max, spread, radius, worse, origin, p_ss, p_fs,
clear share, p_clear, p_rain.
"""
import os
import numpy as np

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "results", "diag_instr")
FIDS = [1, 5, 7, 10, 13, 22]


def grid(v):
    return np.concatenate([np.load(os.path.join(R, f"{v}_F{f}_D30.npy")) for f in FIDS])


for v in ("FEDO", "DO"):
    A = grid(v)
    print(v, "grid shape", A.shape)
    for q, lab in ((9, "10%"), (49, "50%"), (89, "90%"), (97, "98%"), (98, "99%")):
        w = np.nanmean(A[:, 2, q]); c = np.nanmean(A[:, 6, q])
        print(f"  {lab}: worse mean {w:.4f}  clear mean {c:.4f}  1-worse {1 - w:.4f}  clear-(1-worse) {c - (1 - w):+.4f}"
              f"   [medians: worse {np.nanmedian(A[:, 2, q]):.4f} clear {np.nanmedian(A[:, 6, q]):.4f}]")

# raw per-generation check for FEDO: clear(g) vs 1 - worse(g-1); tie share = 1 - worse(g-1) - clear(g)
rows = []
for f in FIDS:
    Z = np.load(os.path.join(R, f"FEDO_F{f}_D30_raw.npz"))
    for k in Z.files:
        M = Z[k]
        x = M[:, 0]; worse = M[:, 3]; clear = M[:, 7]
        rows.append((f, x, worse, clear))

# align on the generation index from the end (all runs have the same number of generations)
lens = {len(r[1]) for r in rows}
print("generations per run:", lens)
L = min(lens)
W = np.stack([r[2][:L] for r in rows]); C = np.stack([r[3][:L] for r in rows]); X = rows[0][1][:L]
ties = 1.0 - W[:, :-1] - C[:, 1:]          # tie share at generation g-1
print("min tie share over all runs and generations:", ties.min().round(6), " (negative would contradict the definitions)")
for target in (0.10, 0.50, 0.90, 0.98):
    g = int(np.argmin(np.abs(X - target)))
    print(f"  gen {g} (budget {X[g]:.4f}): worse(g) {W[:, g].mean():.4f}, worse(g-1) {W[:, g - 1].mean():.4f}, "
          f"clear(g) {C[:, g].mean():.4f}, ties(g-1) {ties[:, g - 1].mean():.4f}, "
          f"success(g-1)=clear(g) {C[:, g].mean():.4f}")
# window means around 98% to show generation-to-generation noise
g98 = int(np.argmin(np.abs(X - 0.98)))
print("worse  g98-5..g98+5:", W[:, g98 - 5:g98 + 6].mean(0).round(3))
print("clear  g98-5..g98+5:", C[:, g98 - 5:g98 + 6].mean(0).round(3))
print("ties   g98-5..g98+5:", ties[:, g98 - 5:g98 + 6].mean(0).round(3))
