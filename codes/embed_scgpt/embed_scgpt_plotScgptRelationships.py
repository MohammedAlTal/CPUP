import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

from .response_figure_style import INK, MUTED, PANEL_LABELS


def plot_scgpt_relationships(relationships: pd.DataFrame) -> Figure:
    """Compare the six measured and predicted correlations on a common scale with signed readout errors."""
    figure = Figure(figsize=(13.1, 6.5))
    navy = "#194f70"
    figure.text(.045, .9, "Which program relationships survive compression?", size=21, weight="bold", color=navy)
    n = relationships["n_targets"].iloc[0]
    figure.text(.045, .839, f"Spearman correlation between program shifts across {n} held-out single-gene targets",
                size=12, color=MUTED)
    axis = figure.add_axes((.335, .25, .375, .46))
    values = relationships[["measured_rho", "pca_rho", "scgpt_rho"]].to_numpy()
    cmap = LinearSegmentedColormap.from_list("program_correlation", ["#94492e", "#f8f5ed", "#006d67"])
    cmap.set_bad("#e4e8eb")
    image = axis.imshow(np.ma.masked_invalid(values), vmin=-1, vmax=1, cmap=cmap, aspect="auto")
    pairs = [f"{PANEL_LABELS[a]}   ·   {PANEL_LABELS[b]}" for a, b in
             relationships[["program_a", "program_b"]].itertuples(index=False, name=None)]
    axis.set_yticks(range(len(pairs)), pairs, size=11)
    axis.set_xticks(range(3), ["RNA", "PCA", "scGPT"], weight="bold", size=12, color=navy)
    axis.xaxis.tick_top()
    axis.tick_params(axis="both", length=0, pad=8)
    axis.set_yticks(np.arange(1, len(pairs)) - .5, minor=True)
    axis.set_xticks([.5, 1.5], minor=True)
    axis.tick_params(which="minor", length=0)
    axis.grid(which="minor", color="white", linewidth=2.5)
    axis.spines[:].set_visible(False)
    for (i, j), value in np.ndenumerate(values):
        axis.text(j, i, f"{value:+.3f}" if np.isfinite(value) else "undefined",
                  ha="center", va="center", size=12, weight="bold", color="white" if abs(value) >= .68 else INK)
    difference = relationships[["pca_minus_rna", "scgpt_minus_rna"]].to_numpy()
    for j, label in enumerate(("PCA − RNA", "scGPT − RNA")):
        x = .788 + j * .132
        figure.text(x, .727, label, ha="center", size=11, weight="bold", color=navy)
        for i, value in enumerate(difference[:, j]):
            y = .25 + .46 * (1 - (i + .5) / len(pairs))
            figure.text(x, y, f"{value:+.3f}" if np.isfinite(value) else "undefined",
                        ha="center", va="center", size=11.5, color=INK)
    legend = figure.colorbar(image, cax=figure.add_axes((.37, .167, .30, .019)), orientation="horizontal",
                             ticks=[-1, -.5, 0, .5, 1])
    legend.outline.set_visible(False)
    legend.ax.tick_params(length=0, labelsize=9, pad=3)
    figure.text(.045, .055, "Each target contributes one lane-matched shift per program. A positive correlation "
                "means the two programs tend to rank the same targets higher.", size=10.4, color=MUTED)
    return figure
