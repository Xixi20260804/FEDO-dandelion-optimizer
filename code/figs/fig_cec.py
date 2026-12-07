"""CEC2017 figures (diagnosis, sensitivity, ablation, comparison, search behaviour)."""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from figs.style import (ALGS, COLOR, FULL_W, MARK, MM, NAME, panel_label, place_figure_legend_below, plt,  # noqa: E402
                        save, sub_caption, row_captions)
from experiments.run_bench import cell_path  # noqa: E402
from experiments.stats import ERR_FLOOR  # noqa: E402

R = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")
S = json.load(open(os.path.join(R, "summary", "main.json")))
FIDS = [1] + list(range(3, 31))
DIMS = [10, 30, 50, 100]
REP12 = [1, 3, 5, 7, 9, 10, 12, 16, 19, 22, 26, 30]
REP8 = [1, 5, 10, 12, 16, 22, 26, 30]


def curves(spec, fid, D, out="cec2017"):
    d = np.load(cell_path(os.path.join(R, out), spec, fid, D))
    return np.maximum(d["curves"], ERR_FLOOR), np.maximum(d["errors"], ERR_FLOOR)


def _legend_handles(algs):
    from matplotlib.lines import Line2D
    return [Line2D([0], [0], color=COLOR[a], marker=MARK[a], ms=3.2, lw=1.1 if a != "fedo_final" else 1.6,
                   label=NAME[a]) for a in algs]


def fig_convergence(D, name):
    fig, axes = plt.subplots(3, 4, figsize=(FULL_W, 138 * MM),
                             gridspec_kw=dict(left=0.075, right=0.995, top=0.99, bottom=0.16, wspace=0.34, hspace=0.62))
    x = np.linspace(300, 30000, 100) / 1000
    for k, (ax, fid) in enumerate(zip(axes.flat, REP12)):
        for a in ALGS[::-1]:
            c, _ = curves(a, fid, D)
            m = c.mean(axis=0)
            ax.plot(x, m, color=COLOR[a], lw=1.6 if a == "fedo_final" else 0.9, marker=MARK[a], ms=2.4,
                    markevery=(k % 3 * 3, 12), zorder=5 if a == "fedo_final" else 2)
        ax.set_yscale("log")
        lo, hi = ax.get_ylim()
        if np.floor(np.log10(lo)) == np.floor(np.log10(hi)):  # no power of ten inside: add the one below
            ax.set_ylim(10 ** np.floor(np.log10(lo)), hi)
        if k % 4 == 0:
            ax.set_ylabel("Mean error")
        if k >= 8:
            ax.set_xlabel("FEs (×10³)")
        ax.set_xlim(0, 30)
    for row in range(3):
        row_captions(axes[row], ["(" + "abcdefghijkl"[4 * row + j] + ") F" + str(REP12[4 * row + j]) for j in range(4)])
    place_figure_legend_below(fig, handles=_legend_handles(ALGS), labels=[NAME[a] for a in ALGS], ncol=10)
    return save(fig, name)


def fig_box(D, name):
    fig, axes = plt.subplots(2, 4, figsize=(FULL_W, 100 * MM),
                             gridspec_kw=dict(left=0.075, right=0.995, top=0.99, bottom=0.08, wspace=0.34, hspace=0.62))
    for k, (ax, fid) in enumerate(zip(axes.flat, REP8)):
        data = [np.log10(curves(a, fid, D)[1]) for a in ALGS]
        bp = ax.boxplot(data, widths=0.6, patch_artist=True, showfliers=True,
                        flierprops=dict(marker="o", ms=1.5, mfc="none", mec="#555555", mew=0.4),
                        medianprops=dict(color="black", lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
                        boxprops=dict(lw=0.6))
        for patch, a in zip(bp["boxes"], ALGS):
            patch.set_facecolor(COLOR[a])
            patch.set_alpha(0.85)
        ax.set_xticks(range(1, len(ALGS) + 1))
        ax.set_xticklabels([NAME[a] for a in ALGS], rotation=90, fontsize=5.8)
        if k % 4 == 0:
            ax.set_ylabel("log$_{10}$ final error")
    for row in range(2):
        row_captions(axes[row], ["(" + "abcdefgh"[4 * row + j] + ") F" + str(REP8[4 * row + j]) for j in range(4)])
    return save(fig, name)


def fig_heatmap(name):
    fig, axes = plt.subplots(1, 4, figsize=(FULL_W, 150 * MM), constrained_layout=True)
    for k, (ax, D) in enumerate(zip(axes, DIMS)):
        Rk = np.array(S["dims"][str(D)]["ranks"])
        im = ax.imshow(Rk, cmap="viridis_r", vmin=1, vmax=10, aspect="auto")
        for i in range(Rk.shape[0]):
            for j in range(Rk.shape[1]):
                v = Rk[i, j]
                ax.text(j, i, f"{v:.0f}" if v == int(v) else f"{v:.1f}", ha="center", va="center", fontsize=5.6,
                        color="white" if v > 6 else "black")
        ax.set_xticks(range(len(ALGS)))
        ax.set_xticklabels([NAME[a] for a in ALGS], rotation=90, fontsize=6.5)
        ax.set_yticks(range(len(FIDS)))
        ax.set_yticklabels([f"F{f}" for f in FIDS] if k == 0 else [], fontsize=6.5)
        ax.tick_params(length=0)
        for s_ in ax.spines.values():
            s_.set_visible(False)
    cb = fig.colorbar(im, ax=axes, orientation="horizontal", fraction=0.025, pad=0.05, aspect=60)
    cb.set_label("Rank on the function (1 = best)")
    cb.set_ticks(range(1, 11))
    row_captions(axes, ["(" + "abcd"[k] + ") $D$ = " + str(D) for k, D in enumerate(DIMS)])
    return save(fig, name)


def _cd_panel(ax, mean_ranks, names, cd, highlight="FEDO"):
    k = len(names)
    order = np.argsort(mean_ranks)
    lo, hi = 1, k
    ax.set_xlim(lo - 0.3, hi + 0.3)
    ax.set_ylim(0, 1.2)
    ax.set_xticks([])
    ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)
    y0 = 0.84
    ax.plot([lo, hi], [y0, y0], color="black", lw=0.7)
    for t in range(lo, hi + 1):
        ax.plot([t, t], [y0, y0 + 0.03], color="black", lw=0.6)
        ax.text(t, y0 + 0.05, str(t), ha="center", va="bottom", fontsize=6)
    # CD bar
    ax.plot([lo, lo + cd], [1.1, 1.1], color="black", lw=1.0)
    ax.text(lo + cd + 0.12, 1.1, f"CD = {cd:.2f}", ha="left", va="center", fontsize=6)
    half = (k + 1) // 2
    for i, j in enumerate(order):
        r = mean_ranks[j]
        left = i < half
        yy = y0 - 0.1 - 0.13 * (i if left else (k - 1 - i))
        xt = lo - 0.25 if left else hi + 0.25
        ax.plot([r, r, xt], [y0, yy, yy], color="#444444", lw=0.6)
        ax.text(xt + (-0.05 if left else 0.05), yy, f"{names[j]} ({r:.2f})", ha="right" if left else "left",
                va="center", fontsize=6, fontweight="bold" if names[j] == highlight else "normal")
    # cliques: maximal groups whose rank span is below CD
    srt = np.sort(mean_ranks)
    cl = []
    for i in range(k):
        jmax = i
        while jmax + 1 < k and srt[jmax + 1] - srt[i] < cd:
            jmax += 1
        if jmax > i and not any(a <= i and jmax <= b for a, b in cl):
            cl.append((i, jmax))
    for n, (a, b) in enumerate(cl):
        yy = y0 - 0.04 - 0.035 * n
        ax.plot([srt[a] - 0.03, srt[b] + 0.03], [yy, yy], color="#C0392B" if n == 0 else "#555555", lw=2.0,
                solid_capstyle="round")


def fig_cd(name):
    fig = plt.figure(figsize=(FULL_W, 120 * MM), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 1.0])
    ax0 = fig.add_subplot(gs[0, :])
    width = 0.2
    xs = np.arange(len(ALGS))
    for i, D in enumerate(DIMS):
        mr = S["dims"][str(D)]["mean_ranks"]
        ax0.bar(xs + (i - 1.5) * width, mr, width, color=["#D6EAF8", "#85C1E9", "#2E86C1", "#1B4F72"][i],
                edgecolor="black", lw=0.3, label=f"$D$ = {D}")
    ax0.set_xticks(xs)
    ax0.set_xticklabels([NAME[a] for a in ALGS])
    ax0.set_ylabel("Friedman mean rank")
    handles, labels = ax0.get_legend_handles_labels()
    ax0.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=4, frameon=False)
    for i, D in enumerate(DIMS):
        ax = fig.add_subplot(gs[1 + i // 2, i % 2])
        d = S["dims"][str(D)]
        _cd_panel(ax, np.array(d["mean_ranks"]), [NAME[a] for a in ALGS], d["cd"])
        ax.text(0.5, -0.04, "(" + "bcde"[i] + ") Critical-difference diagram, $D$ = " + str(D), transform=ax.transAxes,
                ha="center", va="top", fontsize=7.5)
    fig.canvas.draw()
    leg = ax0.get_legend()
    bb = leg.get_window_extent().transformed(ax0.transAxes.inverted())
    ax0.text(0.5, bb.y0 - 0.02, "(a) Friedman mean rank by dimension", transform=ax0.transAxes, ha="center", va="top", fontsize=7.5)
    return save(fig, name)


def fig_wtl(name):
    fig, axes = plt.subplots(1, 4, figsize=(FULL_W, 52 * MM), constrained_layout=True, sharey=True)
    comp = ALGS[1:]
    for k, (ax, D) in enumerate(zip(axes, DIMS)):
        w = S["dims"][str(D)]["wtl"]
        W_ = np.array([w[a]["W"] for a in comp]); T_ = np.array([w[a]["T"] for a in comp]); L_ = np.array([w[a]["L"] for a in comp])
        y = np.arange(len(comp))[::-1]
        ax.barh(y, W_, color="#2E86C1", edgecolor="black", lw=0.3, label="FEDO better (+)")
        ax.barh(y, T_, left=W_, color="#D5D8DC", edgecolor="black", lw=0.3, label="No significant difference (=)")
        ax.barh(y, L_, left=W_ + T_, color="#E67E22", edgecolor="black", lw=0.3, label="FEDO worse (−)")
        ax.set_yticks(y)
        ax.set_yticklabels([NAME[a] for a in comp])
        ax.set_xlim(0, 29)
        ax.set_xlabel("Number of functions")
    h, l = axes[0].get_legend_handles_labels()
    place_figure_legend_below(fig, handles=h, labels=l, ncol=3)
    row_captions(axes, ["(" + "abcd"[k] + ") $D$ = " + str(D) for k, D in enumerate(DIMS)])
    return save(fig, name)


def fig_sensitivity(name):
    sens = json.load(open(os.path.join(R, "summary", "sensitivity.json")))
    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, 55 * MM), constrained_layout=True)
    labels = {"p_hub": ("Hub rate $p_{\\mathrm{hub}}$", ["0.05", "0.1*", "0.2", "0.3"]),
              "share": ("Share of displaced coordinates $s$", ["0.2", "0.5", "0.9", r"$\mathcal{U}(0{,}1)$*"])}
    for k, (ax, par) in enumerate(zip(axes, ["p_hub", "share"])):
        c = sens[par]["cmp"]
        vals = [c["dims"]["30"]["mean_ranks"], c["dims"]["100"]["mean_ranks"], c["pooled"]["mean_ranks"]]
        xs = np.arange(4)
        # all three labels parsed as math text, so that they share one baseline in the SVG/PDF (math sits ~1 pt
        # higher); '$D$ = 30' keeps the word spaces used in the panel captions of the other figures
        for i, (v, lab, col) in enumerate(zip(vals, ["$D$ = 30", "$D$ = 100", "$\\mathregular{Overall}$"],
                                              ["#85C1E9", "#2E86C1", "#1B4F72"])):
            ax.bar(xs + (i - 1) * 0.26, v, 0.26, color=col, edgecolor="black", lw=0.3, label=lab)
        best = int(np.argmin(vals[2]))
        ax.plot(xs[best] + 0.26, vals[2][best] + 0.25, marker="v", color="#C0392B", ms=4)
        ax.set_xticks(xs)
        ax.set_xticklabels(labels[par][1])
        ax.set_xlabel(labels[par][0])
        ax.set_ylabel("Friedman mean rank")
        ax.set_ylim(0, 4.3)
    h, l = axes[0].get_legend_handles_labels()
    place_figure_legend_below(fig, handles=h, labels=l, ncol=3)
    row_captions(axes, ["(a) Hub rate", "(b) Share of displaced coordinates"])
    # the script U comes from a math fallback font that office programs do not have: write the SVG text as outlines
    with plt.rc_context({"svg.fonttype": "path"}):
        return save(fig, name)


def fig_ablation(name):
    ab = json.load(open(os.path.join(R, "summary", "ablation.json")))
    fig, axes = plt.subplots(1, 2, figsize=(FULL_W, 58 * MM), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.7, 1]))
    ax = axes[0]
    xs = np.arange(8)
    for i, D in enumerate(DIMS):
        ax.bar(xs + (i - 1.5) * 0.2, ab["dims"][str(D)]["mean_ranks"], 0.2,
               color=["#D6EAF8", "#85C1E9", "#2E86C1", "#1B4F72"][i], edgecolor="black", lw=0.3, label=f"$D$ = {D}")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"V{i}" for i in range(1, 9)])
    ax.set_ylabel("Friedman mean rank")
    ax.set_xlabel("Ablation variant")
    ax = axes[1]
    eff = ab["effects"]["pooled"]
    keys = ["PRK", "HTG", "IDS", "PRKxHTG", "PRKxIDS", "HTGxIDS"]
    vals = [eff[k] for k in keys]
    y = np.arange(len(keys))[::-1]
    ax.barh(y, vals, color=["#2E86C1" if v < 0 else "#E67E22" for v in vals], edgecolor="black", lw=0.3)
    ax.axvline(0, color="black", lw=0.6)
    from matplotlib.ticker import FuncFormatter
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: ("%.1f" % v).replace("-", "−") if abs(v) > 1e-9 else "0"))
    ax.set_yticks(y)
    ax.set_yticklabels([k.replace("x", " × ") for k in keys])
    ax.set_xlabel("Effect on the overall mean rank\n(negative = improvement)")
    h, l = axes[0].get_legend_handles_labels()
    place_figure_legend_below(fig, handles=h, labels=l, ncol=4)
    row_captions(axes, ["(a) Mean rank by variant and dimension", "(b) Factorial effects"])
    return save(fig, name)


def fig_shift(name):
    algs = ["fedo_final", "do", "gwo", "woa", "hho", "cmaes"]
    fig, axes = plt.subplots(1, 4, figsize=(FULL_W, 50 * MM), constrained_layout=True)
    funcs = ["sphere", "ellipsoid", "rastrigin", "ackley"]
    titles = ["Sphere", "Ellipsoid", "Rastrigin", "Ackley"]
    for k, ax in enumerate(axes):
        for a in algs[::-1]:
            d = np.load(os.path.join(R, "diag_shift", f"{a}_D30.npz"))
            E = d["errors"][k]  # (radii, runs)
            med = np.median(E, axis=1)
            ax.plot(d["radii"], med, color=COLOR[a], marker=MARK[a], ms=3, lw=1.6 if a == "fedo_final" else 0.9)
        ax.set_yscale("log")
        ax.set_xticks([0, 20, 40, 60, 80])
        ax.set_xlabel("Distance of the optimum\nfrom the origin, $r$")
        if k == 0:
            ax.set_ylabel("Median final error")
    place_figure_legend_below(fig, handles=_legend_handles(algs), labels=[NAME[a] for a in algs], ncol=6)
    row_captions(axes, ["(" + "abcd"[k] + ") " + titles[k] for k in range(4)])
    return save(fig, name)


def _instr(var, fid):
    return np.load(os.path.join(R, "diag_instr", f"{var}_F{fid}_D30.npy"))  # (runs, 9, 100)


def fig_instrument(name):
    fids = [1, 5, 7, 10, 13, 22]
    grid = np.linspace(0.01, 1, 100)[:99] * 100  # the last generation (alpha = 0) is degenerate
    fig, axes = plt.subplots(1, 4, figsize=(FULL_W, 50 * MM),
                             gridspec_kw=dict(left=0.085, right=0.99, top=0.96, bottom=0.33, wspace=0.72))
    floor = 1e-10
    # (a) origin share of DO's landing displacement
    A = np.concatenate([_instr("DO", f)[:, 3, :99] for f in fids])
    ax = axes[0]
    ax.fill_between(grid, np.nanpercentile(A, 25, axis=0), np.nanpercentile(A, 75, axis=0), color=COLOR["do"], alpha=0.25, lw=0)
    ax.plot(grid, np.nanmedian(A, axis=0), color=COLOR["do"], lw=1.2)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("Origin-dependent share of\nthe DO landing displacement")
    # (b) spread and (c) radius
    for col, k, lab in [(1, 0, "Population spread"), (2, 1, "Distance to the best site")]:
        ax = axes[col]
        for var, c in [("DO", COLOR["do"]), ("FEDO", COLOR["fedo_final"])]:
            B = np.maximum(np.concatenate([_instr(var, f)[:, k, :99] for f in fids]), floor)
            ax.fill_between(grid, np.nanpercentile(B, 25, axis=0), np.nanpercentile(B, 75, axis=0), color=c, alpha=0.2, lw=0)
            ax.plot(grid, np.nanmedian(B, axis=0), color=c, lw=1.2, label=var)
        ax.set_yscale("log")
        ax.set_ylim(floor, 1.5)
        ax.set_ylabel(lab + "\n(fraction of the box diagonal)")
    # (d) landing success of clear-weather and rainy-weather seeds
    ax = axes[3]
    for var, c in [("DO", COLOR["do"]), ("FEDO", COLOR["fedo_final"])]:
        C_ = np.concatenate([_instr(var, f)[:, 7, :99] for f in fids])
        Rn = np.concatenate([_instr(var, f)[:, 8, :99] for f in fids])
        ax.plot(grid, np.nanmean(C_, axis=0), color=c, lw=1.2, ls="-", label=f"{var}, clear-weather seeds")
        ax.plot(grid, np.nanmean(Rn, axis=0), color=c, lw=1.2, ls="--", label=f"{var}, rainy-weather seeds")
    ax.set_ylim(0, 1)
    ax.set_ylabel("Share of landings that\nimprove on the parent site")
    for ax in axes:
        ax.set_xlim(0, 100)
        ax.set_xlabel("Budget used (%)")
    row_captions(axes, ["(" + "abcd"[k] + ")" for k in range(4)])
    h2, l2 = axes[3].get_legend_handles_labels()
    place_figure_legend_below(fig, handles=h2, labels=l2, ncol=4)
    return save(fig, name)


def fig_diversity(name):
    fids = [1, 5, 7, 10, 13, 22]
    grid = np.linspace(0.01, 1, 100)[:99] * 100  # the last generation (alpha = 0) is degenerate, as in fig_instrument
    fig, axes = plt.subplots(2, 4, figsize=(FULL_W, 96 * MM),
                             gridspec_kw=dict(left=0.08, right=0.995, top=0.99, bottom=0.12, wspace=0.62, hspace=0.75))
    floor = 1e-10
    for k, fid in enumerate(fids):
        ax = axes.flat[k]
        for var, c in [("DO", COLOR["do"]), ("FEDO", COLOR["fedo_final"])]:
            B = np.maximum(_instr(var, fid)[:, 0, :99], floor)
            ax.fill_between(grid, np.nanpercentile(B, 25, axis=0), np.nanpercentile(B, 75, axis=0), color=c, alpha=0.2, lw=0)
            ax.plot(grid, np.nanmedian(B, axis=0), color=c, lw=1.2, label=var)
        ax.set_yscale("log")
        if k % 4 == 0:
            ax.set_ylabel("Population spread")
        ax.set_xlabel("Budget used (%)")
    ax = axes.flat[6]
    for var, c in [("DO", COLOR["do"]), ("FEDO", COLOR["fedo_final"])]:
        Cs = np.concatenate([_instr(var, f)[:, 6, :99] for f in fids])
        ax.plot(grid, np.nanmean(Cs, axis=0), color=c, lw=1.2, label=var)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("Share of seeds in\nclear-weather flight")
    ax.set_xlabel("Budget used (%)")
    ax = axes.flat[7]
    for var, c in [("DO", COLOR["do"]), ("FEDO", COLOR["fedo_final"])]:
        Wr = np.concatenate([_instr(var, f)[:, 2, :99] for f in fids])
        ax.plot(grid, np.nanmean(Wr, axis=0), color=c, lw=1.2, label=var)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Share of landings worse\nthan the parent site")
    ax.set_xlabel("Budget used (%)")
    for ax in axes.flat:
        ax.set_xlim(0, 100)
    caps =["F" + str(f_) for f_ in fids] + ["clear-weather share", "landings worse than the parent"]
    for row in range(2):
        row_captions(axes[row], ["(" + "abcdefgh"[4 * row + j] + ") " + caps[4 * row + j] for j in range(4)])
    h, l = axes.flat[0].get_legend_handles_labels()
    place_figure_legend_below(fig, handles=h, labels=l, ncol=2)
    return save(fig, name)


if __name__ == "__main__":
    which = sys.argv[1:] or ["shift", "instrument", "sensitivity", "ablation", "conv30", "conv100", "box100", "heat", "cd", "wtl", "diversity"]
    jobs = {"shift": lambda: fig_shift("Fig02_origin_dependence"),
            "instrument": lambda: fig_instrument("Fig03_instrumentation"),
            "sensitivity": lambda: fig_sensitivity("Fig05_sensitivity"),
            "ablation": lambda: fig_ablation("Fig06_ablation"),
            "conv30": lambda: fig_convergence(30, "Fig07_convergence_D30"),
            "conv100": lambda: fig_convergence(100, "Fig08_convergence_D100"),
            "box100": lambda: fig_box(100, "Fig09_boxplots_D100"),
            "heat": lambda: fig_heatmap("Fig10_rank_heatmaps"),
            "cd": lambda: fig_cd("Fig11_friedman_cd"),
            "wtl": lambda: fig_wtl("Fig12_wilcoxon"),
            "diversity": lambda: fig_diversity("Fig13_search_behaviour")}
    for w in which:
        print(jobs[w]())
