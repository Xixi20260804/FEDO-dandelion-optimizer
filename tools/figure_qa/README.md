# tools/figure_qa/

The figure scripts (`code/figs/style.py`, used by `code/figs/fig_cec.py` and `code/figs/fig_apps.py`, and
`revision/figures/make_fig6.py`) use three optional figure quality-control helpers from this folder, or from the
folder named by the environment variable `FEDO_FIGURE_QA`:

| File | Used for |
|---|---|
| `check_text_occlusion.py` | `place_legend_below`, `place_figure_legend_below` (legend placement) and `assert_no_text_occlusion` (text-over-data check) |
| `audit_panel_alignment.py` | panel alignment check |
| `audit_figure_collisions.py` | collision audit of the exported PDF |

These helpers are not part of this release (see the README, section 6.3). Without them the figure scripts print
`figure QA helpers not installed; text-occlusion check skipped`, take the legend placement from
`code/figs/legend_layout.py` (the same placement), report the collision audit as "NOT RUN" and write every
figure. If `check_text_occlusion.py` is installed, `make_fig6.py` also needs `audit_panel_alignment.py` (as in the
first release). The plotted values do not depend on the helpers: every figure is drawn from the stored read-outs
and raw results listed in the README.
