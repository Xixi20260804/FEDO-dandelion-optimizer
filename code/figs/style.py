"""Shared figure style for the manuscript (Python / matplotlib backend).

Every data figure uses: Arial, 7.5 pt text, no top titles (captions go under the
figure in the manuscript), panel letters top-left, legends below the plotting area,
one fixed colour and marker per algorithm in every figure (FEDO red, DO blue).
save() runs the text-occlusion audit on the live figure, exports PNG (600 dpi) and
vector PDF/SVG, and runs the PDF collision audit (both audits optional: tools/figure_qa/README.md).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

# figure-QA helpers (check_text_occlusion.py, audit_panel_alignment.py, audit_figure_collisions.py):
# folder FEDO_FIGURE_QA, default <repository>/tools/figure_qa (see README)
_REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
QA_DIR = os.environ.get("FEDO_FIGURE_QA", os.path.join(_REPO, "tools", "figure_qa"))
NF_SCRIPTS = QA_DIR
for p in (QA_DIR, NF_SCRIPTS):
    if p not in sys.path:
        sys.path.insert(0, p)
try:  # optional helpers: without them the figures are still drawn and saved, only the QA checks are skipped
    from check_text_occlusion import assert_no_text_occlusion, place_figure_legend_below, place_legend_below  # noqa: E402
    HAVE_FIGURE_QA = True
except ImportError:  # legend placement from the local implementation (same placement), no occlusion check
    from figs.legend_layout import place_figure_legend_below, place_legend_below  # noqa: E402,F401
    HAVE_FIGURE_QA = False
    print("figure QA helpers not installed; text-occlusion check skipped")

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "figures")
os.makedirs(OUT_DIR, exist_ok=True)

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7.5,
    "axes.titlesize": 7.5,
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
    # math text in Arial too: the SVG keeps text as text and places each math glyph with the metrics of its font,
    # so a font the reader lacks (DejaVu Sans, matplotlib's default) is substituted in WPS and glyphs collide
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.sf": "Arial",
    "mathtext.cal": "cmsy10",  # calligraphic capitals (script U of U(0,1)), bundled with matplotlib
    "mathtext.fallback": "stixsans",
    "axes.unicode_minus": False,
    "savefig.dpi": 600,
})

MM = 1 / 25.4
FULL_W = 170 * MM  # full-page width figure
HALF_W = 85 * MM

# display names, colours and markers fixed across all figures
ALGS = ["fedo_final", "do", "gwo", "woa", "hho", "coa", "sboa", "bka", "rbmo", "cpo"]
NAME = {"fedo_final": "FEDO", "do": "DO", "gwo": "GWO", "woa": "WOA", "hho": "HHO", "coa": "COA",
        "sboa": "SBOA", "bka": "BKA", "rbmo": "RBMO", "cpo": "CPO", "lshade": "L-SHADE", "jso": "jSO",
        "cmaes": "CMA-ES", "mdo": "mDO", "rwdo": "RWDO"}
COLOR = {"fedo_final": "#C0392B", "do": "#2E6DB4", "gwo": "#7F8C8D", "woa": "#A3C9A8", "hho": "#E3B23C",
         "coa": "#8E6C8A", "sboa": "#3BA99C", "bka": "#D98880", "rbmo": "#5D6D7E", "cpo": "#B7950B",
         "lshade": "#1B4F72", "jso": "#117864", "cmaes": "#6C3483", "mdo": "#85C1E9", "rwdo": "#A9CCE3"}
MARK = {"fedo_final": "o", "do": "s", "gwo": "^", "woa": "v", "hho": "D", "coa": "P", "sboa": "X",
        "bka": "<", "rbmo": ">", "cpo": "h", "lshade": "*", "jso": "p", "cmaes": "d", "mdo": "1", "rwdo": "2"}


def panel_label(ax, letter, x=-0.16, y=1.04):
    ax.text(x, y, f"({letter})", transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")


def sub_caption(ax, text, pad_pt=4.0):
    """Sub-figure caption centred BELOW the panel (below tick and axis labels)."""
    from matplotlib.transforms import offset_copy
    fig = ax.figure
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bb = ax.get_tightbbox(r).transformed(ax.transAxes.inverted())
    tr = offset_copy(ax.transAxes, fig=fig, y=-pad_pt, units="points")
    return ax.text(0.5, bb.y0, text, transform=tr, ha="center", va="top", fontsize=7.5)


def save(fig, name, check=True, strict=False):
    """Occlusion audit on the live figure, export PNG/PDF/SVG, PDF collision audit."""
    base = os.path.join(OUT_DIR, name)
    if check and HAVE_FIGURE_QA:
        assert_no_text_occlusion(fig, strict=strict)
        try:
            from audit_panel_alignment import require_matplotlib_panel_alignment
            require_matplotlib_panel_alignment(fig, json_out=base + ".alignment.json", tolerance_pt=1.5,
                                               gutter_tolerance_pt=1.5, strict=False)
            print(f"[{name}] panel alignment: PASS")
        except Exception as e:  # report, do not hide
            print(f"[{name}] panel alignment: {type(e).__name__}: {str(e)[:400]}")
    elif check:  # the two checks above draw the figure once each, and constrained layout settles over
        fig.canvas.draw()  # successive draws: draw twice here too, so that the layout is the same
        fig.canvas.draw()
    # one bounding box for all three files: 'tight' is computed per backend, and the SVG and PNG of a figure
    # then differ in aspect (Figure 17 by 1.2%), while the docx draws the SVG in the PNG's frame
    fig.canvas.draw()
    bb = fig.get_tightbbox(fig.canvas.get_renderer()).padded(mpl.rcParams["savefig.pad_inches"])
    fig.savefig(base + ".png", dpi=600, bbox_inches=bb)
    fig.savefig(base + ".pdf", bbox_inches=bb)
    fig.savefig(base + ".svg", bbox_inches=bb)
    plt.close(fig)
    py = sys.executable
    audit = os.path.join(NF_SCRIPTS, "audit_figure_collisions.py")
    if not os.path.isfile(audit):  # optional QA tool absent: the PNG/PDF/SVG files are already written
        print(f"[{name}] collision audit: NOT RUN (audit_figure_collisions.py not found in {NF_SCRIPTS})")
        return base + ".png", "NOT RUN"
    r = subprocess.run([py, audit, base + ".pdf", "--json-out", base + ".collision-audit.json"],
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    status = "PASS" if r.returncode == 0 else ("FIX" if r.returncode == 1 else "NOT AUDITABLE")
    tail = (r.stdout or "").strip().splitlines()[-3:]
    print(f"[{name}] collision audit: {status} | " + " / ".join(tail))
    return base + ".png", status


def row_captions(axes, texts, pad_pt=4.0):
    """Captions under a row of panels, all at the height of the lowest panel decoration.
    Each caption is a child of its own axes, so constrained layout reserves room for it."""
    axes = list(axes)
    fig = axes[0].figure
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    low = min(ax.get_tightbbox(r).y0 for ax in axes) - pad_pt * fig.dpi / 72.0  # display units
    out = []
    for ax, t in zip(axes, texts):
        yax = ax.transAxes.inverted().transform((0.0, low))[1]
        out.append(ax.text(0.5, yax, t, transform=ax.transAxes, ha="center", va="top", fontsize=7.5))
    return out
