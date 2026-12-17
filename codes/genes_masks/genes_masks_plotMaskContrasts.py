from itertools import combinations

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from .ensemble_display import PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED


def plot_mask_contrasts(contrasts):
    """Show the change in absolute RNA correlation error with paired target bootstrap ranges."""
    data = contrasts.loc[contrasts.metric.eq("absolute_edge_gap") & contrasts.contrast.eq("markers_minus_random")]
    pairs = [*combinations(PRIMARY_PROGRAMS, 2), ("overall", "overall")]
    names = dict(zip(PRIMARY_PROGRAMS, ["G1/S", "MHC-I", "glycolysis", "erythroid output"]))
    fields = ["estimate", "lower_95", "upper_95"]
    largest = data[fields].abs().to_numpy().max()
    limit = max(.1, np.ceil(largest * 10) / 10)
    ticks = np.linspace(-limit, limit, 5)
    fig = Figure(figsize=(13.7, 7.5), facecolor="white")
    fig.text(.036, .924, "Do the marker genes help preserve RNA correlations?", size=19.5, color=INK, weight="bold")
    fig.text(.037, .864, "Norman K562   /   105 held-out targets   /   Error after removing 21 markers "
             "minus mean error after removing 21 matched random genes", size=10.8, color=MUTED)
    fig.add_artist(Line2D([.036, .964], [.823] * 2, color=FAINT, lw=1))
    fig.text(.036, .768, "Program pair", color=INK, size=11.8, weight="bold")
    fig.text(.036, .716, "Spearman correlations", color=MUTED, size=9.6)
    top, bottom = .676, .218
    step = (top - bottom) / len(pairs)
    fig.add_artist(Rectangle((.031, bottom), .938, step, transform=fig.transFigure,
                             facecolor="#EAF3F7", edgecolor="none", zorder=-1))
    for i, (a, b) in enumerate(pairs):
        y = top - (i + .5) * step
        if a == "overall":
            label = "Mean across six pairs"
        else:
            first = "Glycolysis" if names[a] == "glycolysis" else names[a]
            label = f"{first} and {names[b]}"
        fig.text(.036, y, label, va="center", color=INK, size=10.4, weight="bold" if a == "overall" else "normal")
        if i:
            fig.add_artist(Line2D([.036, .964], [y + step / 2] * 2, lw=.55, color=FAINT, zorder=-.5))
    for x, model, name, color in [(.235, "pca", "PCA", "#205EAD"), (.613, "scgpt", "scGPT", "#843894")]:
        table = data.loc[data.model.eq(model)].set_index(["program_a", "program_b"]).loc[pairs, fields]
        fig.text(x, .768, name, size=12.4, color=color, weight="bold")
        fig.text(x, .716, "Smaller error", color=MUTED, size=9.4)
        fig.text(x + .19, .716, "Larger error", color=MUTED, size=9.4, ha="right")
        fig.text(x + .28, .716, "Change [95% range]", color=MUTED, size=9.4, ha="center")
        ax = fig.add_axes([x, bottom, .19, top - bottom])
        ax.patch.set_visible(False)
        ax.spines[:].set_visible(False)
        ax.set_xlim(-limit * 1.04, limit * 1.04)
        ax.set_ylim(len(pairs) - .5, -.5)
        ax.set_xticks(ticks, ["0" if v == 0 else f"{v:+.2f}".replace("-", "−") for v in ticks])
        ax.set_yticks([])
        ax.tick_params(length=0, pad=6, labelsize=8.7, colors=MUTED)
        ax.axvline(0, color=MUTED, lw=1, ls=(0, (3, 2)), zorder=1)
        for i, (estimate, low, high) in enumerate(table.to_numpy()):
            ax.hlines(i, low, high, color=color, linewidth=3.2, zorder=2)
            ax.vlines([low, high], i - .095, i + .095, color=color, linewidth=1.3, zorder=2)
            ax.vlines(estimate, i - .21, i + .21, color=INK, linewidth=2.6, zorder=3)
            y = top - (i + .5) * step
            fig.text(x + .28, y, f"{estimate:+.3f}  [{low:+.3f}, {high:+.3f}]".replace("-", "−"),
                     va="center", ha="center", color=INK, size=9.3, weight="bold" if i == 6 else "normal")
    fig.add_artist(Line2D([.036, .964], [.15] * 2, color=FAINT, lw=1))
    fig.text(.036, .096, "Error is the absolute gap from the measured RNA correlation. "
             "Positive values mean a larger gap after hiding the markers than after hiding matched genes.",
             color=INK, size=9.5)
    fig.text(.036, .047, "Dark ticks show observed differences. Lines span the middle 95% of 5,000 paired "
             "target resamples with the readouts and gene masks held fixed.", color=MUTED, size=9.5)
    return fig
