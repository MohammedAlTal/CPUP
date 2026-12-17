import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_pca_readout(metrics: pd.DataFrame) -> Figure:
    """Show prediction accuracy and measured split-half repeatability for each RNA program."""
    programs = [panel for panel in PANEL_LABELS if panel in set(metrics["panel_id"])]
    rows = metrics.set_index("panel_id").loc[programs]
    figure = Figure(figsize=(12.8, 6.25))
    navy = "#194f70"
    figure.add_artist(Rectangle((.033, .833), .005, .112, transform=figure.transFigure,
                                facecolor=navy, linewidth=0))
    figure.text(.052, .906, "Which RNA program shifts can PCA recover?",
                color=navy, size=20, weight="bold")
    n_targets = int(rows["n_targets"].iloc[0])
    figure.text(.052, .849, f"{n_targets} held-out single-gene targets   ·   Four fixed RNA programs   ·   "
                "32 principal components", color=MUTED, size=11.5)
    axis = figure.add_axes((.191, .252, .316, .408))
    figure.text(.195, .755, "Across-target rank agreement", size=13, weight="bold", color=INK)
    colors = ["#00766c", "#8b9ba4"]
    for j, (column, legend) in enumerate([("shift_spearman", "PCA vs RNA"), ("split_half_spearman", "RNA halves")]):
        bars = axis.barh(np.arange(len(rows)) + (j - .5) * .31, rows[column], height=.266,
                         color=colors[j], label=legend)
        for bar, value in zip(bars, rows[column]):
            if np.isfinite(value):
                axis.text(value + (.022 if value >= 0 else -.022), bar.get_y() + bar.get_height() / 2,
                          f"{value:.2f}", va="center", ha="left" if value >= 0 else "right",
                          fontsize=9, color=INK)
            else:
                axis.text(.01, bar.get_y() + bar.get_height() / 2, "undefined",
                          va="center", ha="left", fontsize=9, color=INK)
    axis.set_xlim(-1.13, 1.16)
    axis.set_ylim(len(rows) - .5, -.5)
    axis.set_yticks(range(len(rows)), [PANEL_LABELS[key] for key in rows.index], size=11)
    axis.set_xticks([-1, -.5, 0, .5, 1])
    axis.tick_params(axis="y", length=0, pad=9)
    axis.set_xlabel("Spearman correlation")
    axis.spines["left"].set_visible(False)
    axis.axvline(0, color="#788b94", linewidth=.7)
    axis.grid(axis="x", color=FAINT, linewidth=.8)
    axis.set_axisbelow(True)
    axis.legend(loc="lower center", bbox_to_anchor=(.5, 1.005), ncol=2, frameon=False,
                borderaxespad=0, handlelength=1.1, columnspacing=1.1, fontsize=9.6)
    figure.text(.636, .738, "Within-target agreement", ha="center", weight="bold", size=12, color=INK)
    figure.text(.636, .686, "Median cell-level ρ", ha="center", size=10, color=MUTED)
    figure.text(.854, .738, "Target shift error", ha="center", weight="bold", size=12, color=INK)
    figure.text(.854, .686, "MAE in UCell score units", ha="center", size=10, color=MUTED)
    for i, item in enumerate(rows.itertuples()):
        y = .252 + .408 * (1 - (i + .5) / len(rows))
        for x, value, digits in ((.636, item.median_within_target_spearman, 3), (.854, item.shift_mae, 4)):
            figure.text(x, y, f"{value:.{digits}f}" if np.isfinite(value) else "undefined",
                        ha="center", va="center", size=12, color=INK)
    figure.text(.052, .062, "RNA halves measure how consistently two disjoint cell samples rank the activations. "
                "Within-target agreement compares cells exposed to the same activation.", size=10.15, color=MUTED)
    return figure
