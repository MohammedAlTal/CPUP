import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import INK, MUTED, PANEL_LABELS


def plot_pca_relationships(relationships: pd.DataFrame) -> Figure:
    """Plot all six RNA and PCA rank correlations with their signed differences."""
    figure = Figure(figsize=(12.8, 6.9))
    navy = "#194f70"
    figure.add_artist(Rectangle((.033, .846), .005, .106, transform=figure.transFigure,
                                facecolor=navy, linewidth=0))
    figure.text(.052, .91, "Does PCA preserve the relationships between RNA programs?",
                color=navy, size=19, weight="bold")
    n_targets = int(relationships["n_targets"].iloc[0])
    figure.text(.052, .854, f"{n_targets} held-out single-gene targets   ·   Spearman correlation between "
                "control-relative program shifts across targets", color=MUTED, size=11.2)
    axis = figure.add_axes((.345, .244, .383, .459))
    values = relationships[["measured_rho", "pca_rho"]].to_numpy()
    cmap = LinearSegmentedColormap.from_list("pca_relationship", ["#94492e", "#f8f5ed", "#006d67"])
    cmap.set_bad("#e4e8eb")
    image = axis.imshow(np.ma.masked_invalid(values), vmin=-1, vmax=1, cmap=cmap,
                        aspect="auto", interpolation="nearest")
    labels = [f"{PANEL_LABELS[a]}   ·   {PANEL_LABELS[b]}" for a, b in
              relationships[["program_a", "program_b"]].itertuples(index=False, name=None)]
    axis.set_yticks(range(len(labels)), labels, fontsize=11)
    axis.set_xticks([0, 1], ["Measured RNA", "PCA prediction"], weight="bold", size=12, color=navy)
    axis.xaxis.tick_top()
    axis.tick_params(axis="both", length=0, pad=8)
    axis.set_yticks(np.arange(1, len(labels)) - .5, minor=True)
    axis.set_xticks([.5], minor=True)
    axis.tick_params(which="minor", length=0)
    axis.grid(which="minor", color="white", linewidth=2.3)
    for spine in axis.spines.values():
        spine.set_visible(False)
    figure.text(.816, .722, "PCA − RNA", size=12, weight="bold", color=navy, ha="center")
    for i, difference in enumerate(relationships["rho_difference"]):
        y = .244 + .459 * (1 - (i + .5) / len(labels))
        figure.text(.816, y, f"{difference:+.3f}" if np.isfinite(difference) else "undefined",
                    ha="center", va="center", size=12, color=INK)
        for j, value in enumerate(values[i]):
            axis.text(j, i, f"{value:+.3f}" if np.isfinite(value) else "undefined",
                      ha="center", va="center", size=13, weight="bold",
                      color="white" if abs(value) >= .69 else INK)
    legend_axis = figure.add_axes((.405, .165, .257, .018))
    legend = figure.colorbar(image, cax=legend_axis, orientation="horizontal", ticks=[-1, -.5, 0, .5, 1])
    legend.outline.set_visible(False)
    legend_axis.tick_params(length=0, labelsize=9, pad=3)
    figure.text(.052, .053, "Positive values mean targets with higher scores in one program also tend to "
                "rank higher in the other. Each target contributes one shift per program.", size=10.1, color=MUTED)
    return figure
