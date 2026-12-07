"""Figure 6 of the revised manuscript: 2^4 factorial ablation of FEDO on CEC2017.

Factors: coordinate rewrite (R), binomial landing mask (M), hub-tree guidance (H), informed dispersal
switch (I); 16 variants, D = 10, 30, 50, 100, 29 functions, 30 runs, 30,000 FEs.

Data (no number is computed here for plotting):
  * mean ranks of the 16 variants: table "Friedman mean ranks of the 16 variants" of section E1 of
    rev1/results/summary/report_rev_fac_origin_e3.md (the JSON read-out does not store them);
  * main effects, two-factor interactions and pooled 95% bootstrap CIs:
    rev1/results/summary/facts_rev_fac_origin_e3.json -> factorial.effects (cross-checked against the
    effects table of the same report section).
The main effects and interactions are also recomputed from the reported ranks as a consistency check
only (Equation (27) of the manuscript); the plotted values are the stored ones.

Style follows the submitted Figure 6 (Arial, 7.5 pt labels, 6.5 pt ticks, blue dimension shades
#D6EAF8/#85C1E9/#2E86C1/#1B4F72, FEDO red, DO blue, sub-captions "(a) ..." under the panels, legend
below the figure). Run:
  python make_fig6.py
Outputs: fig6_factorial.png (300 dpi) in rev1/figures; QA files (PDF, alignment and collision JSON)
in rev1/figures/tmp.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FuncFormatter, MultipleLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SUMMARY = ROOT / "revision" / "results" / "summary"
FACTS = SUMMARY / "facts_rev_fac_origin_e3.json"
REPORT = SUMMARY / "report_rev_fac_origin_e3.md"
OUT_PNG = HERE / "fig6_factorial.png"
QA_DIR = HERE / "tmp"
QA_DIR.mkdir(exist_ok=True)
QA_PDF = QA_DIR / "fig6_factorial.pdf"

# figure-QA helpers (check_text_occlusion.py, audit_panel_alignment.py, audit_figure_collisions.py):
# folder FEDO_FIGURE_QA, default <repository>/tools/figure_qa (see README)
FIG_QA = Path(os.environ.get("FEDO_FIGURE_QA", str(ROOT / "tools" / "figure_qa")))
NF_SCRIPTS = FIG_QA
for p in (str(FIG_QA), str(NF_SCRIPTS)):
    if p not in sys.path:
        sys.path.insert(0, p)
try:  # optional helpers: without them the figure is still drawn and saved, only the QA checks are skipped
    from check_text_occlusion import assert_no_text_occlusion, format_report, place_figure_legend_below  # noqa: E402
    HAVE_FIGURE_QA = True
except ImportError:  # legend placement from the local implementation in code/figs (same placement)
    sys.path.insert(0, str(ROOT / "code"))
    from figs.legend_layout import place_figure_legend_below  # noqa: E402
    HAVE_FIGURE_QA = False
    print("figure QA helpers not installed; text-occlusion check skipped")

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7.5,
    "axes.labelsize": 7.5,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "legend.fontsize": 7,
    "axes.spines.right": False,
    "axes.spines.top": False,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "lines.linewidth": 1.0,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.sf": "Arial",
    "axes.unicode_minus": False,
})

MM = 1 / 25.4
FIG_W, FIG_H = 170 * MM, 96 * MM  # exported as the whole canvas: 170 mm = full page width
DIMS = [10, 30, 50, 100]
DIM_COLOR = ["#D6EAF8", "#85C1E9", "#2E86C1", "#1B4F72"]  # as in the submitted Figure 6
FEDO_RED, DO_BLUE = "#C0392B", "#2E6DB4"                  # algorithm colours used in every figure
BAND = "#EBEBEB"
# vertical position inside a row: D = 10, 30, 50, 100, pooled (top to bottom, as in the legend)
OFFS = [0.36, 0.18, 0.0, -0.18, -0.36]
MS = 3.2  # marker size (pt)
TERMS = ["R", "M", "H", "I", "RxM", "RxH", "RxI", "MxH", "MxI", "HxI"]
TERM_LABEL = {"R": "R (rewrite)", "M": "M (mask)", "H": "H (HTG)", "I": "I (IDS)"}


# --------------------------------------------------------------------------- data
def _section_e1(text):
    start = text.index("## E1.")
    end = text.index("## E2.")
    return text[start:end]


def read_ranks(path):
    """Mean ranks of the 16 variants from the E1 table of the report: {code: [D10, D30, D50, D100, pooled]}."""
    sec = _section_e1(path.read_text(encoding="utf-8"))
    ranks = {}
    for line in sec.splitlines():
        m = re.match(r"^\| ([R-][M-][H-][I-]) \|(.*)\|\s*$", line)
        if m:
            vals = [float(v) for v in m.group(2).split("|")]
            assert len(vals) == 5, line
            ranks[m.group(1)] = vals
    assert len(ranks) == 16, f"expected 16 variants, found {len(ranks)}"
    return ranks


def read_effect_table(path):
    """Effects table of the report (rounded), used only to cross-check the JSON values."""
    sec = _section_e1(path.read_text(encoding="utf-8"))
    out = {}
    for line in sec.splitlines():
        m = re.match(r"^\| (R|M|H|I|[RMH]x[MHI]) \| ([^|]+)\| ([^|]+)\| ([^|]+)\| ([^|]+)\| ([+-][0-9.]+) \[([+-][0-9.]+), ([+-][0-9.]+)\] \|", line)
        if m:
            out[m.group(1)] = [float(m.group(k)) for k in range(2, 9)]
    assert len(out) == 10, f"expected 10 effect rows, found {len(out)}"
    return out


def load():
    facts = json.loads(FACTS.read_text(encoding="utf-8"))
    eff = facts["factorial"]["effects"]
    labels = facts["factorial"]["labels"]
    ranks = read_ranks(REPORT)
    assert sorted(labels) == sorted(ranks), "variant codes differ between JSON and report"
    table = read_effect_table(REPORT)
    for t in TERMS:   # JSON (full precision) must round to the report table
        stored = eff[t]["per_dim"] + [eff[t]["pooled"]] + list(eff[t]["ci"])
        for a, b in zip(stored, table[t]):
            assert abs(round(a, 2) - b) < 1e-9 or abs(a - b) <= 0.005 + 1e-9, (t, a, b)
    return ranks, eff


def check_effects_from_ranks(ranks, eff):
    """Recompute main effects and interactions (Eq. (27)) from the 2-decimal ranks; report the largest gap."""
    pos = {"R": 0, "M": 1, "H": 2, "I": 3}
    codes = list(ranks)
    worst = 0.0
    for j in range(5):  # D = 10, 30, 50, 100, pooled
        r = {c: ranks[c][j] for c in codes}
        on = lambda f, c: c[pos[f]] != "-"  # noqa: E731
        for t in TERMS:
            if "x" not in t:
                val = np.mean([r[c] for c in codes if on(t, c)]) - np.mean([r[c] for c in codes if not on(t, c)])
            else:
                a, b = t.split("x")
                e_on = (np.mean([r[c] for c in codes if on(a, c) and on(b, c)])
                        - np.mean([r[c] for c in codes if not on(a, c) and on(b, c)]))
                e_off = (np.mean([r[c] for c in codes if on(a, c) and not on(b, c)])
                         - np.mean([r[c] for c in codes if not on(a, c) and not on(b, c)]))
                val = 0.5 * (e_on - e_off)
            ref = eff[t]["per_dim"][j] if j < 4 else eff[t]["pooled"]
            worst = max(worst, abs(val - ref))
    print(f"[check] effects recomputed from the reported ranks: largest difference {worst:.4f} rank units")
    assert worst < 0.02, "effects do not match the ranks"


def variant_label(code):
    # same names as Table 5 of the revised manuscript
    names = {"RMHI": "FEDO", "----": "DO", "--H-": "HTG-only"}
    if code in names:
        return names[code]
    on = [c for c in code if c != "-"]
    return ("DO+" + on[0]) if len(on) == 1 else "+".join(on)


def minus(v, _=None):
    if abs(v) < 1e-9:
        return "0"
    s = f"{v:g}"
    return s.replace("-", "\u2212")


# --------------------------------------------------------------------------- figure
def dim_handles():
    return [Line2D([0], [0], ls="none", marker="o", ms=MS, mfc=c, mec="black", mew=0.35, label=f"$D$ = {d}")
            for d, c in zip(DIMS, DIM_COLOR)]


def draw_points(ax, y, values, zorder=3):
    """values: [D10, D30, D50, D100, pooled] for one row centred at y."""
    for k, (v, c) in enumerate(zip(values[:4], DIM_COLOR)):
        ax.plot([v], [y + OFFS[k]], ls="none", marker="o", ms=MS, mfc=c, mec="black", mew=0.35, zorder=zorder)
    ax.plot([values[4]], [y + OFFS[4]], ls="none", marker="D", ms=MS * 0.95, mfc="black", mec="black",
            mew=0.35, zorder=zorder + 1)


def panel_ranks(ax, ranks):
    order = sorted(ranks, key=lambda c: ranks[c][4])  # best pooled rank at the top
    n = len(order)
    ys = np.arange(n)[::-1].astype(float)
    for code, y in zip(order, ys):
        if code in ("RMHI", "----"):
            ax.axhspan(y - 0.5, y + 0.5, color=BAND, lw=0, zorder=0)
        draw_points(ax, y, ranks[code])
    ax.set_yticks(ys)
    ax.set_yticklabels([variant_label(c) for c in order])
    for lab, code in zip(ax.get_yticklabels(), order):
        if code == "RMHI":
            lab.set_color(FEDO_RED)
            lab.set_fontweight("bold")
        elif code == "----":
            lab.set_color(DO_BLUE)
            lab.set_fontweight("bold")
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(3.0, 13.4)
    ax.xaxis.set_major_locator(MultipleLocator(2))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.grid(axis="x", which="major", color="#D9D9D9", lw=0.4, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.set_xlabel("Friedman mean rank among the 16 variants\n(lower = better)")
    return order


def panel_effects(ax, eff):
    n = len(TERMS)
    ys = np.arange(n)[::-1].astype(float)
    for t, y in zip(TERMS, ys):
        e = eff[t]
        draw_points(ax, y, list(e["per_dim"]) + [e["pooled"]])
    pooled = np.array([eff[t]["pooled"] for t in TERMS])
    lo = np.array([eff[t]["ci"][0] for t in TERMS])
    hi = np.array([eff[t]["ci"][1] for t in TERMS])
    assert np.all(lo <= pooled) and np.all(pooled <= hi)
    ci = ax.errorbar(pooled, ys + OFFS[4], xerr=[pooled - lo, hi - pooled], fmt="none", ecolor="black",
                     elinewidth=0.8, capsize=1.6, capthick=0.8, zorder=3.5, label="Pooled 95% CI")
    ax.axvline(0, color="black", lw=0.6, zorder=1)
    ax.axhline(ys[3] - 0.5, color="#9E9E9E", lw=0.5, ls=(0, (3, 2)), zorder=1)  # main effects | interactions
    ax.set_yticks(ys)
    ax.set_yticklabels([TERM_LABEL.get(t, t.replace("x", " \u00d7 ")) for t in TERMS])
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlim(-6.4, 1.7)
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.xaxis.set_major_formatter(FuncFormatter(minus))
    ax.grid(axis="x", which="major", color="#D9D9D9", lw=0.4, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0, pad=3)
    ax.set_xlabel("Effect on the mean rank\n(negative = improvement)")
    return ci


def row_captions(axes, texts, pad_pt=4.0):
    """Sub-captions centred under each panel, all at the height of the lowest panel decoration
    (as in the submitted figures). They are children of the axes, so constrained layout keeps room."""
    fig = axes[0].figure
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    low = min(ax.get_tightbbox(r).y0 for ax in axes) - pad_pt * fig.dpi / 72.0
    for ax, t in zip(axes, texts):
        yax = ax.transAxes.inverted().transform((0.0, low))[1]
        ax.text(0.5, yax, t, transform=ax.transAxes, ha="center", va="top", fontsize=7.5)


def build():
    ranks, eff = load()
    check_effects_from_ranks(ranks, eff)
    fig, axes = plt.subplots(1, 2, figsize=(FIG_W, FIG_H), constrained_layout=True,
                             gridspec_kw=dict(width_ratios=[1.0, 1.0]))
    fig.get_layout_engine().set(w_pad=4 / 72, h_pad=4 / 72, wspace=0.06)
    panel_ranks(axes[0], ranks)
    ci = panel_effects(axes[1], eff)
    pooled_h = Line2D([0], [0], ls="none", marker="D", ms=MS * 0.95, mfc="black", mec="black", label="Pooled")
    handles = dim_handles() + [pooled_h, ci]
    labels = [h.get_label() for h in handles]
    place_figure_legend_below(fig, handles=handles, labels=labels, ncol=6, handletextpad=0.4, columnspacing=1.6)
    row_captions(list(axes), ["(a) Mean rank of the 16 variants by dimension", "(b) Main effects and two-factor interactions"])
    return fig


def save(fig):
    if HAVE_FIGURE_QA:
        findings = assert_no_text_occlusion(fig)
        print(format_report(findings, title="fig6_factorial (live figure)"))
        try:
            from audit_panel_alignment import require_matplotlib_panel_alignment
            require_matplotlib_panel_alignment(fig, json_out=str(QA_DIR / "fig6_factorial.alignment.json"),
                                               tolerance_pt=1.5, gutter_tolerance_pt=1.5, strict=True)
            print("[fig6] panel alignment: PASS")
        except Exception as e:  # report, do not hide
            print(f"[fig6] panel alignment: {type(e).__name__}: {str(e)[:600]}")
            raise
    else:  # the two checks above draw the figure once each, and constrained layout settles over successive
        fig.canvas.draw()  # draws: draw twice here too, so that the layout is the same
        fig.canvas.draw()
    # whole canvas (no 'tight' crop): constrained layout keeps every artist inside it (checked above:
    # no text-outside-canvas finding), and PNG and PDF then have exactly the same 170 mm frame
    fig.savefig(OUT_PNG, dpi=300)
    fig.savefig(QA_PDF)
    # vector copy (text kept as text): the submitted Figure 6 paragraph also holds an SVG blip
    # (asvg:svgBlip), which Word draws in preference to the PNG, so the SVG must be replaced as well
    fig.savefig(HERE / "fig6_factorial.svg")
    w, h = fig.get_size_inches()
    print(f"[fig6] saved {OUT_PNG} and {QA_PDF} ({w / MM:.1f} x {h / MM:.1f} mm)")


def audit_pdf():
    py = sys.executable
    audit = NF_SCRIPTS / "audit_figure_collisions.py"
    if not audit.is_file():  # optional QA tool absent: the PNG, PDF and SVG files are already written
        print(f"[fig6] collision audit: NOT RUN (audit_figure_collisions.py not found in {NF_SCRIPTS})")
        return 0
    r = subprocess.run([py, str(audit), str(QA_PDF), "--json-out", str(QA_DIR / "fig6_factorial.collision-audit.json"),
                        "--overlay-pdf", str(QA_DIR / "fig6_factorial.collision-audit.pdf")],
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    print(r.stdout.strip())
    if r.stderr.strip():
        print(r.stderr.strip())
    print(f"[fig6] collision audit exit code {r.returncode}")
    return r.returncode


if __name__ == "__main__":
    f = build()
    save(f)
    rc = audit_pdf()
    if rc != 0:  # no SystemExit on success, so that check_text_occlusion.py can run this script
        sys.exit(rc)
