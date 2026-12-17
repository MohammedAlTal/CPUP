from itertools import product

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from .ensemble_display import PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_mask_readout(metrics):
    """Label program rank agreement and absolute error for the original, marker and control inputs."""
    rows = list(product(PRIMARY_PROGRAMS, ["pca", "scgpt"]))
    random = sorted(set(metrics["mask"]) - {"unmasked", "markers"})
    colors = ["#2763B2", "#D34E3E", "#784DB9"]
    fig = Figure(figsize=(13.3, 8.4), facecolor="white")
    fig.text(.036, .934, "How well do the readouts recover each RNA program?", color=INK, size=19.5, weight="bold")
    fig.text(.037, .883, f"Norman K562   /   {metrics.n_targets.iloc[0]} held-out targets   /   "
             "Five folds   /   Same RNA scores and target assignments for every readout", color=MUTED, size=10.8)
    fig.add_artist(Line2D([.036, .964], [.848] * 2, color=FAINT, lw=1))
    labels = ["Unmasked", "21 program markers removed", f"21 matched genes removed   ·   mean of {len(random)} random sets"]
    fig.legend(handles=[Patch(color=color, label=label) for color, label in zip(colors, labels)],
               ncol=3, frameon=False, handlelength=1, borderaxespad=0, handletextpad=.6,
               columnspacing=2.7, loc="center left", bbox_to_anchor=(.031, .805), prop={"size": 10.2})
    for x, label in zip([.036, .208, .292, .657],
                        ["RNA program", "Readout", "Rank agreement", "Mean absolute error"]):
        fig.text(x, .737, label, color=INK, size=11.3, weight="bold")
    top, bottom = .714, .196
    step = (top - bottom) / len(rows)
    for i, (panel, model) in enumerate(rows):
        y = top - (i + .5) * step
        if i % 2 == 0:
            fig.text(.036, y - .5 * step, PANEL_LABELS[panel], color=INK, size=10.7, va="center", weight="bold")
            if i:
                fig.add_artist(Line2D([.036, .964], [y + .5 * step] * 2, color=FAINT, lw=.8))
        fig.text(.208, y, "PCA" if model == "pca" else "scGPT", va="center", color=INK, size=10.3)
    for x, metric in zip([.292, .657], ["shift_spearman", "shift_mae"]):
        scores = metrics.pivot(index=["panel_id", "model"], columns="mask", values=metric).loc[rows]
        series = [scores.unmasked, scores.markers, scores[random].mean(axis=1)]
        ax = fig.add_axes([x, bottom, .306, top - bottom])
        ax.set_ylim(len(rows) - .5, -.5)
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=FAINT, linewidth=.65)
        ax.axvline(0, color=MUTED, lw=.75)
        ax.tick_params(length=0, labelsize=9.1, colors=MUTED, pad=5)
        if metric == "shift_spearman":
            low = min(0, np.floor(scores.min().min() * 4) / 4)
            ax.set_xlim(low - (.2 if low < 0 else 0), 1.19)
            ax.set_xticks(np.arange(low, 1.01, .25))
            ax.set_xlabel("Spearman ρ   ·   higher is better", labelpad=6, size=10)
        else:
            limit = max(a.max() for a in series) * 1.24
            ticks = MaxNLocator(nbins=5, min_n_ticks=3).tick_values(0, limit)
            ax.set_xticks(ticks[(ticks >= 0) & (ticks <= limit)])
            ax.set_xlim(0, limit)
            ax.set_xlabel("UCell score units   ·   lower is better", labelpad=6, size=10)
        for offset, series_values, color in zip([-.273, 0, .273], series, colors):
            bars = ax.barh(np.arange(len(rows)) + offset, series_values, height=.218, color=color)
            digits = 3 if metric == "shift_spearman" else 4
            ax.bar_label(bars, labels=[f"{value:.{digits}f}".replace("-", "−") for value in series_values],
                         size=8.3, color=INK, padding=3, bbox={"facecolor": "white", "lw": 0, "pad": .2})
    fig.text(.036, .071, "Rank agreement compares predicted and measured shifts across targets. "
             "Error measures how far the predictions are from the observed shifts.", color=INK, size=9.7)
    fig.text(.036, .031, "Each shift compares activated cells with controls from the same technical lanes. "
             "Each target was held out during readout fitting.", color=MUTED, size=9.4)
    return fig
