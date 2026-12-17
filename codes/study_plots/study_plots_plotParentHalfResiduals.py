import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from .ensemble_display import PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_parent_half_residuals(summary: pd.DataFrame) -> Figure:
    """Plot same- and opposite-half rank agreement and the range of their paired differences."""
    figure = Figure(figsize=(9.2, 4.6), facecolor="white")
    programs = list(PRIMARY_PROGRAMS)
    stats = summary.set_index(["panel_id", "metric"])
    blue, plum, teal = "#3768AE", "#83428F", "#087E83"
    figure.text(.042, .91, "Disjoint parent measurements weaken G1/S residual agreement", size=15,
                color=INK, weight="bold")
    figure.text(.043, .839, "104 development doubles   ·   Five held-out folds   ·   Ten balanced splits in both directions",
                size=9.4, color=MUTED)
    figure.add_artist(Line2D([.042, .965], [.79, .79], transform=figure.transFigure, color=FAINT, lw=.85))
    figure.text(.043, .71, "A   Correction versus observed departure", size=10.7, color=INK, weight="bold")
    figure.text(.545, .71, "B   Drop from changing the parent reference", size=10.7, color=INK, weight="bold")
    left = figure.add_axes([.178, .24, .292, .37])
    right = figure.add_axes([.55, .24, .296, .37])
    y = np.arange(len(programs))
    for offset, metric, shade in ((-.16, "same_spearman", blue), (.16, "opposite_spearman", plum)):
        values = stats.xs(metric, level="metric").loc[programs, "median"]
        bars = left.barh(y + offset, values, height=.267, color=shade)
        left.bar_label(bars, fmt="%.3f", padding=3, size=7.9, color=INK)
    left.set_yticks(y, [PANEL_LABELS[p] for p in programs], fontsize=8.5)
    left.set_xlabel("Median Spearman correlation", fontsize=8.3, color=INK, labelpad=5)
    left.set_xlim(0, .82)
    left.set_xticks([0, .2, .4, .6, .8])
    for ax in [left, right]:
        ax.set_ylim(len(programs) - .5, -.5)
        ax.tick_params(axis="both", length=0, colors=MUTED, labelsize=8.1)
        ax.spines[:].set_visible(False)
        ax.grid(axis="x", color=FAINT, lw=.7)
        ax.set_axisbelow(True)
    figure.legend(handles=[Patch(color=blue, label="Same half"), Patch(color=plum, label="Opposite half")],
                  loc="center left", bbox_to_anchor=(.174, .649), frameon=False, ncol=2,
                  handlelength=1.05, columnspacing=1.2, prop={"size": 8.0})
    diff = stats.xs("same_minus_opposite_spearman", level="metric").loc[programs]
    right.axvline(0, ls=(0, (2, 2)), lw=1.1, color=MUTED, zorder=1)
    right.set_yticks([])
    right.set_xticks([-.10, 0, .15, .30, .45])
    right.set_xlim(-.105, .505)
    right.set_xlabel("Same minus opposite Spearman correlation", fontsize=8.3, color=INK, labelpad=5)
    for i, row in enumerate(diff.itertuples()):
        right.hlines(i, row.minimum, row.maximum, color="#84BFC0", lw=3.)
        right.vlines([row.minimum, row.maximum], i - .10, i + .10, color=teal, lw=1.)
        right.plot(row.median, i, marker="D", color=teal, ms=6, mec="white", mew=.55)
        right.text(1.036, i, f"{row.median:+.3f}", transform=right.get_yaxis_transform(),
                   va="center", ha="left", size=8.5, color=INK, weight="bold")
    figure.text(.544, .641, "Line spans all 20 rotations", size=8.1, color=MUTED)
    right.text(1.036, 1.067, "Median", transform=right.transAxes, fontsize=8.1, color=MUTED, weight="bold")
    figure.text(.043, .102, "Within each rotation the correction and double measurement stay fixed. Only the parent sum used in the residual changes.",
                color=MUTED, size=8.)
    figure.text(.043, .051, "Rotations reuse the same screen and pairs. The plotted ranges describe variation across cell splits.", color=MUTED, size=8.)
    return figure
