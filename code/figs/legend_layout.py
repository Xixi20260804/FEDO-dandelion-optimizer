"""Legend placement below the plotting area, for the figure scripts (code/figs/style.py and
revision/figures/make_fig6.py). They use it when the optional figure-QA helpers (tools/figure_qa/README.md) are not
installed. The placement is the one the figures were made with:

- place_figure_legend_below(fig, ...): one legend for the whole figure, centred below all panels. Under constrained
  layout the legend is added with loc="outside lower center", so the layout engine reserves room for it; otherwise
  its top edge is put gap_pt points below the lowest panel decoration (tick labels, axis labels, sub-captions).
- place_legend_below(ax, ...): the legend of one axes, centred below its x tick labels and x label and gap_pt points
  further down; the offset is in points, so later layout changes do not push the legend into the tick labels.

Neither function checks whether text overlaps the data; that check is part of the optional helpers.
"""
from __future__ import annotations

from matplotlib.layout_engine import ConstrainedLayoutEngine
from matplotlib.transforms import offset_copy

__all__ = ["place_figure_legend_below", "place_legend_below"]


def _collect(fig):
    """Labelled artists of all axes (the first artist of each label, axes in order); removes the axes legends."""
    handles, labels = [], []
    for ax in fig.axes:
        for handle, label in zip(*ax.get_legend_handles_labels()):
            if label not in labels:
                handles.append(handle)
                labels.append(label)
        if ax.get_legend() is not None:
            ax.get_legend().remove()
    return handles, labels


def place_figure_legend_below(fig, handles=None, labels=None, *, ncol=None, gap_pt=4.0, **legend_kwargs):
    """Shared legend centred below all panels; returns the Legend."""
    if handles is None:
        handles, labels = _collect(fig)
    if not handles:
        raise ValueError("no labelled artists to place in a legend")
    kw = {"ncol": ncol or min(len(labels), 5), "frameon": False, **legend_kwargs}
    if isinstance(fig.get_layout_engine(), ConstrainedLayoutEngine):
        return fig.legend(handles, labels, loc="outside lower center", **kw)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bottom = min(ax.get_tightbbox(renderer).y0 for ax in fig.axes if ax.get_visible())
    top = (bottom - gap_pt * fig.dpi / 72.0) / fig.bbox.height  # figure fraction
    return fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, top),
                      bbox_transform=fig.transFigure, **kw)


def place_legend_below(ax, *, ncol=None, gap_pt=4.0, **legend_kwargs):
    """Axes legend moved outside, centred below the x tick labels and x label; returns the Legend."""
    fig = ax.figure
    handles, labels = ax.get_legend_handles_labels()
    old = ax.get_legend()
    if old is not None:
        if not handles:  # legend made from explicit handles: keep them
            handles = list(old.legend_handles)
            labels = [t.get_text() for t in old.get_texts()]
        if old.get_title().get_text():
            legend_kwargs.setdefault("title", old.get_title().get_text())
        if old.get_texts():
            legend_kwargs.setdefault("fontsize", old.get_texts()[0].get_fontsize())
        old.remove()
    if not handles:
        raise ValueError("no labelled artists to place in a legend")
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    axes_bottom = ax.get_window_extent(renderer).y0
    xaxis_box = ax.xaxis.get_tightbbox(renderer)  # drawn tick labels, axis label and offset text
    lowest = min(axes_bottom, xaxis_box.y0) if xaxis_box is not None else axes_bottom
    below_pt = (axes_bottom - lowest) * 72.0 / fig.dpi + gap_pt
    kw = {"loc": "upper center", "ncol": ncol or min(len(labels), 4), "frameon": False, **legend_kwargs}
    anchor = offset_copy(ax.transAxes, fig=fig, x=0.0, y=-below_pt, units="points")
    return ax.legend(handles, labels, bbox_to_anchor=(0.5, 0.0), bbox_transform=anchor, **kw)
