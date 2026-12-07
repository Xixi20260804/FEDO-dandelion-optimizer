"""Application figures (Section 6)."""
from __future__ import annotations

import json
import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
warnings.filterwarnings("ignore")
from figs.style import ALGS, COLOR, FULL_W, MARK, MM, NAME, place_figure_legend_below, plt, row_captions, save  # noqa: E402
from experiments.run_bench import cell_path  # noqa: E402

R = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")
RO = json.load(open(os.path.join(R, "summary", "apps_readout.json")))
ACT_COL = ["#D5D8DC", "#5D6D7E", "#3BA99C", "#C0392B", "#E3B23C", "#2E6DB4"]
ACT_LAB = ["Coursework (AC)", "Laboratory research (LR)", "Field practice (FP)", "Technology extension (TE)",
           "Innovation project (IE)", "Industry internship (II)"]
RULE_NAME = {"coordinated_greedy": "Coordinated greedy", "menu_first_come": "Menu first-come",
             "self_selected": "Self-selected", "uniform_curriculum": "Uniform curriculum",
             "best_fit_assignment": "Best-fit assignment", "hardship_premium": "Hardship premium",
             "preference_first": "Preference first"}


def J(out, alg, inst):
    d = np.load(cell_path(os.path.join(R, out), alg, inst, 0))
    return -d["errors"], -d["curves"]


def _handles(algs):
    from matplotlib.lines import Line2D
    return [Line2D([0], [0], color=COLOR[a], marker=MARK[a], ms=3.2, lw=1.6 if a == "fedo_final" else 1.0,
                   label=NAME[a]) for a in algs]


def _conv(ax, out, inst):
    x = np.linspace(300, 30000, 100) / 1000
    for a in ALGS[::-1]:
        _, c = J(out, a, inst)
        ax.plot(x, c.mean(axis=0), color=COLOR[a], lw=1.6 if a == "fedo_final" else 0.9, marker=MARK[a], ms=2.3,
                markevery=(3, 12), zorder=5 if a == "fedo_final" else 2)
    ax.set_xlim(0, 30)
    ax.set_xlabel("FEs (×10³)")
    ax.set_ylabel("Mean objective $J$")


def _box(ax, out, inst, rules=()):
    data = [J(out, a, inst)[0] for a in ALGS]
    bp = ax.boxplot(data, widths=0.6, patch_artist=True, showfliers=True,
                    flierprops=dict(marker="o", ms=1.5, mfc="none", mec="#555555", mew=0.4),
                    medianprops=dict(color="black", lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
                    boxprops=dict(lw=0.6))
    for patch, a in zip(bp["boxes"], ALGS):
        patch.set_facecolor(COLOR[a])
        patch.set_alpha(0.85)
    for (lab, val, ls) in rules:
        ax.axhline(val, color="black", lw=0.8, ls=ls, label=lab, zorder=0)
    ax.set_xticks(range(1, len(ALGS) + 1))
    ax.set_xticklabels([NAME[a] for a in ALGS], rotation=90, fontsize=6)
    ax.set_ylabel("Final objective $J$")


def fig_dps(name):
    fig, axes = plt.subplots(1, 4, figsize=(FULL_W, 62 * MM),
                             gridspec_kw=dict(left=0.07, right=0.995, top=0.97, bottom=0.36, wspace=0.55))
    _conv(axes[0], "apps", "DPS-4")
    v = RO["dps"]["DPS-4"]
    _box(axes[1], "apps", "DPS-4", rules=[("Coordinated greedy", v["coordinated_greedy"]["J"], "--"),
                                         ("Self-selected", v["self_selected"]["J"], ":")])
    # (c) activity mix by term
    ax = axes[2]
    w = 0.36
    for side, (plan, dx) in enumerate([("FEDO", -0.2), ("coordinated_greedy", 0.2)]):
        mix = np.array(v[plan]["mix"], float)
        mix = mix / mix.sum(axis=1, keepdims=True)
        bottom = np.zeros(4)
        for a in range(6):
            ax.bar(np.arange(4) + dx, mix[:, a], w, bottom=bottom, color=ACT_COL[a], edgecolor="black", lw=0.3,
                   label=ACT_LAB[a] if side == 0 else None, alpha=1.0 if side == 0 else 0.45)
            bottom += mix[:, a]
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels([f"T{t}" for t in range(1, 5)])
    ax.set_xlabel("Term")
    ax.set_ylabel("Share of the cohort")
    ax.set_ylim(0, 1)
    # (d) readiness distribution
    ax = axes[3]
    plans = ["FEDO", "coordinated_greedy", "self_selected", "menu_first_come"]
    labs = ["FEDO", "Coord. greedy", "Self-selected", "Menu first-come"]
    data = [np.array(v[p]["readiness"]) for p in plans]
    bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=True,
                    flierprops=dict(marker="o", ms=1.5, mfc="none", mec="#555555", mew=0.4),
                    medianprops=dict(color="black", lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
                    boxprops=dict(lw=0.6))
    for patch, c in zip(bp["boxes"], [COLOR["fedo_final"], "#AAB7B8", "#D5D8DC", "#EAEDED"]):
        patch.set_facecolor(c)
    ax.set_xticks(range(1, 5))
    ax.set_xticklabels(labs, rotation=90, fontsize=6)
    ax.set_ylabel("Readiness at graduation")
    row_captions(axes, ["(a) Convergence (DPS-4)", "(b) Final objective (DPS-4)", "(c) Activity mix by term (DPS-4)",
                        "(d) Student readiness (DPS-4)"], pad_pt=6.0)  # clear of the rotated labels in (d)
    h = _handles(ALGS)
    from matplotlib.patches import Patch
    h2 = [Patch(facecolor=ACT_COL[a], edgecolor="black", lw=0.3, label=ACT_LAB[a]) for a in range(6)]
    from matplotlib.lines import Line2D
    h3 = [Line2D([0], [0], color="black", ls="--", lw=0.8, label="Coordinated greedy (rule)"),
          Line2D([0], [0], color="black", ls=":", lw=0.8, label="Self-selected (rule)")]
    place_figure_legend_below(fig, handles=h + h3 + h2, labels=[x.get_label() for x in h + h3 + h2], ncol=6)
    return save(fig, name)


def fig_vgpm(name):
    fig, axes = plt.subplots(1, 4, figsize=(FULL_W, 60 * MM),
                             gridspec_kw=dict(left=0.07, right=0.995, top=0.97, bottom=0.36, wspace=0.55))
    _conv(axes[0], "apps", "VGPM-4")
    from fedo.problems.vgpm import get_problem
    from fedo.problems import baselines as B
    inst = get_problem("VGPM-4").meta["instance"]
    hp, bf = B.hardship_premium(inst)["J"], B.best_fit_assignment(inst)["J"]
    _box(axes[1], "apps", "VGPM-4", rules=[("Hardship premium", hp, "--"), ("Best-fit assignment", bf, ":")])
    # (c) warm start: gain over the rule's placement, per algorithm, averaged over the four instances
    ax = axes[2]
    gains = []
    for a in ALGS:
        g = []
        for nm in ["VGPM-1", "VGPM-2", "VGPM-3", "VGPM-4"]:
            rule = B.hardship_premium(get_problem(nm).meta["instance"])["J"]
            g.append(100.0 * (J("apps_seeded", a, nm)[0].mean() - rule) / rule)
        gains.append(np.mean(g))
    ax.bar(range(len(ALGS)), gains, color=[COLOR[a] for a in ALGS], edgecolor="black", lw=0.3)
    ax.set_xticks(range(len(ALGS)))
    ax.set_xticklabels([NAME[a] for a in ALGS], rotation=90, fontsize=6)
    ax.set_ylabel("Gain over the rule's placement (%)")
    # (d) fill rate by remoteness
    ax = axes[3]
    v = RO["vgpm"]["VGPM-4"]
    cases = [("FEDO", "FEDO", COLOR["fedo_final"]), ("best_fit_assignment", "Best-fit assignment", "#AAB7B8"),
             ("hardship_premium", "Hardship premium", "#5D6D7E"), ("preference_first", "Preference first", "#EAEDED")]
    for i, (k, lab, c) in enumerate(cases):
        ax.bar(np.arange(3) + (i - 1.5) * 0.2, v[k]["fill_by_remoteness"], 0.2, color=c, edgecolor="black", lw=0.3, label=lab)
    ax.set_xticks(np.arange(3))
    ax.set_xticklabels(["Urban", "County", "Remote"])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Share of seats filled")
    row_captions(axes, ["(a) Convergence (VGPM-4)", "(b) Final objective (VGPM-4)", "(c) Warm start from the rule",
                        "(d) Seats filled by remoteness"], pad_pt=6.0)  # VGPM-4 is named in the figure caption
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    h = _handles(ALGS)
    h3 = [Line2D([0], [0], color="black", ls="--", lw=0.8, label="Hardship premium (rule)"),
          Line2D([0], [0], color="black", ls=":", lw=0.8, label="Best-fit assignment (rule)")]
    h4 = [Patch(facecolor=c, edgecolor="black", lw=0.3, label=lab + " (d)") for k, lab, c in cases]
    hs = h + h3 + h4
    place_figure_legend_below(fig, handles=hs, labels=[x.get_label() for x in hs], ncol=6)
    return save(fig, name)


def fig_linked(name):
    L = RO["linked"]
    S = RO["sensitivity"]
    fig, axes = plt.subplots(1, 3, figsize=(FULL_W, 58 * MM),
                             gridspec_kw=dict(left=0.07, right=0.995, top=0.97, bottom=0.30, wspace=0.45))
    # (a) competence profile at graduation under four pathway regimes
    ax = axes[0]
    regimes = [("FEDO", "FEDO pathways", COLOR["fedo_final"]), ("coordinated_greedy", "Coordinated greedy", "#5D6D7E"),
               ("menu_first_come", "Menu first-come", "#AAB7B8"), ("uniform_curriculum", "Uniform curriculum", "#E3B23C")]
    comps = ["PK", "PS", "RI", "CE", "CN"]
    for i, (k, lab, c) in enumerate(regimes):
        ax.bar(np.arange(5) + (i - 1.5) * 0.2, L[k]["competence_mean"], 0.2, color=c, edgecolor="black", lw=0.3, label=lab)
    ax.set_xticks(np.arange(5))
    ax.set_xticklabels(comps)
    ax.set_ylim(0, 0.85)
    ax.set_ylabel("Mean competence at graduation")
    # (b) realised public value after matching (FEDO matching, 10 runs; rule markers)
    ax = axes[1]
    for i, (k, lab, c) in enumerate(regimes):
        pv = np.array(L[k]["FEDO_public_value"])
        ax.errorbar(i - 0.12, pv.mean(), yerr=pv.std(ddof=1), color=c, marker="o", ms=5, mec="black", mew=0.4,
                    lw=0.8, capsize=2, ls="none", label="FEDO matching (mean ± SD, 10 runs)" if i == 0 else None)
        ax.plot(i + 0.12, L[k]["rules"]["hardship_premium"]["public_value"], marker="D", color=c, mec="black",
                mew=0.4, ms=4.5, ls="none", label="Hardship-premium matching" if i == 0 else None)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["FEDO", "Coord.\ngreedy", "Menu\nfirst-come", "Uniform"], fontsize=6.5)
    ax.set_xlim(-0.6, 3.6)
    ax.set_ylim(0.45, 0.62)
    ax.set_ylabel("Realised public value per graduate")
    # (c) gain of FEDO over the coordinated-greedy plan as the theory-practice synergy grows
    ax = axes[2]
    zs = [0.0, 0.3, 0.6]
    gain = [np.mean([m["J"] for m in S[f"DPS:zeta={z}"]["FEDO"]]) - S[f"DPS:zeta={z}"]["rules"]["coordinated_greedy"]["J"] for z in zs]
    sd = [np.std([m["J"] for m in S[f"DPS:zeta={z}"]["FEDO"]], ddof=1) for z in zs]
    ax.errorbar(zs, gain, yerr=sd, color=COLOR["fedo_final"], marker="o", ms=3.5, lw=1.2, capsize=2)
    ax.set_xticks(zs)
    ax.set_xlabel("Theory-practice synergy $\\zeta$")
    ax.set_ylabel("FEDO plan minus coordinated-\ngreedy plan (objective $J$)")
    ax.set_xlim(-0.08, 0.68)
    ax.set_ylim(0, 0.075)
    row_captions(axes, ["(a) Competences by pathway regime", "(b) Value realised after matching",
                        "(c) Gain from sequencing (DPS-3)"])
    h, l = axes[0].get_legend_handles_labels()
    h2, l2 = axes[1].get_legend_handles_labels()
    place_figure_legend_below(fig, handles=h + h2, labels=l + l2, ncol=5)
    return save(fig, name)


if __name__ == "__main__":
    which = sys.argv[1:] or ["dps", "vgpm", "linked"]
    jobs = {"dps": lambda: fig_dps("Fig15_dps"), "vgpm": lambda: fig_vgpm("Fig16_vgpm"),
            "linked": lambda: fig_linked("Fig17_linked")}
    for w in which:
        print(jobs[w]())
