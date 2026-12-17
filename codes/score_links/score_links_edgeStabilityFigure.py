import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def edge_stability_figure(estimates: pd.DataFrame) -> Figure:
    """Align each measured RNA association with both paired readout differences and their intervals."""
    figure = Figure(figsize=(13, 6.7), facecolor="white")
    figure.text(.035, .923, "How closely do the readouts preserve RNA relationships?",
                size=19, weight="bold", color=INK)
    figure.text(.036, .865, "Norman K562   /   105 single-gene activations   /   Each target was held out when fitting its readout",
                size=10.8, color=MUTED)
    figure.add_artist(Line2D([.035, .967], [.823, .823], color=FAINT, lw=1))
    figure.text(.036, .765, "Program pair", fontsize=11, weight="bold")
    figure.text(.326, .765, "Measured RNA", fontsize=11, weight="bold", ha="center")
    figure.text(.036, .717, "Across target responses", fontsize=9.2, color=MUTED)
    top, bottom = .68, .214
    row_height = (top - bottom) / 6
    levels = estimates.loc[estimates.metric.eq("rna"), ["program_a", "program_b"]].to_numpy()
    values = estimates.set_index(["metric", "program_a", "program_b"])
    colors = LinearSegmentedColormap.from_list("association", ["#F39661", "#F6F8FA", "#32BDA8"])
    columns = [("rna", "Full"), ("rna_opposite", "Cross-half"), ("partial_rna", "Partial")]
    for j, (_, label) in enumerate(columns):
        figure.text(.245 + j * .081, .717, label, ha="center", fontsize=9.2, color=MUTED)
    for i, (left, right) in enumerate(levels):
        mid = top - (i + .5) * row_height
        figure.text(.036, mid, f"{PANEL_LABELS[left]}\n{PANEL_LABELS[right]}",
                    va="center", size=9.8, linespacing=1.16, color=INK)
        if i:
            figure.add_artist(Line2D([.035, .191], [mid + row_height / 2] * 2, color=FAINT, lw=.6))
        for j, (metric, _) in enumerate(columns):
            value = values.loc[(metric, left, right), "estimate"]
            x = .245 + j * .081
            figure.add_artist(Rectangle((x - .039, mid - .036), .078, .072,
                                        color=colors(.5 + value), lw=0, transform=figure.transFigure))
            figure.text(x, mid, f"{value:+.3f}", weight="bold", va="center", ha="center", size=10)

    for x, metric, label, color in [(.481, "pca_minus_rna", "PCA − RNA", "#2163C3"),
                                    (.743, "scgpt_minus_rna", "scGPT − RNA", "#9D398F")]:
        figure.text(x, .765, label, size=11.3, weight="bold", color=color)
        figure.text(x, .717, "Paired 95% interval", size=9.2, color=MUTED)
        figure.text(x + .209, .717, "Δρ", size=9.2, weight="bold", ha="center", color=MUTED)
        axis = figure.add_axes([x, bottom, .178, top - bottom])
        axis.set_xlim(-.61, .61)
        axis.set_ylim(5.5, -.5)
        axis.set_yticks([])
        axis.set_xticks([-.5, 0, .5], ["−0.5", "0", "+0.5"])
        axis.spines[:].set_visible(False)
        axis.tick_params(length=0, labelsize=9, pad=4)
        axis.axvline(0, color="#6C7987", lw=1.05, linestyle=(0, (3, 2)))
        for i in np.arange(6):
            axis.axhline(i, color="#E7EDF2", lw=.8, zorder=0)
            row = values.loc[(metric, *levels[i])]
            axis.hlines(i, row.lower_95, row.upper_95, color=color, lw=3.6, capstyle="butt")
            axis.vlines(row.estimate, i - .17, i + .17, color=INK, lw=2.1)
            axis.text(1.175, i, f"{row.estimate:+.3f}", transform=axis.get_yaxis_transform(),
                      va="center", ha="center", size=10, weight="bold", color=color)
    figure.add_artist(Line2D([.035, .967], [.145, .145], color=FAINT, lw=1))
    figure.text(.036, .091, "RNA shows Spearman ρ using all cells, the mean of two opposite-half correlations, and ranks adjusted for the other two programs.",
                color=MUTED, size=9.1)
    figure.text(.036, .045, "Each dark tick marks the readout correlation minus full RNA ρ. Bars span the middle 95% of paired target resamples with the readouts fixed.",
                color=MUTED, size=9.1)
    return figure
