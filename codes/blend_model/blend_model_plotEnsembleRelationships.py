import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .ensemble_display import RELATIONSHIP_SOURCES
from .response_figure_style import INK, MUTED, PANEL_LABELS


def plot_ensemble_relationships(relationships: pd.DataFrame, cohort_label: str) -> Figure:
    """Display measured and predicted rank correlations for all six program pairs on one fixed scale."""
    rho = relationships.pivot(index=["program_a", "program_b"], columns="source", values="spearman_rho")
    order = relationships[["program_a", "program_b"]].drop_duplicates()
    rho = rho.reindex(index=pd.MultiIndex.from_frame(order), columns=list(RELATIONSHIP_SOURCES))
    n = int(relationships["n_pairs"].iloc[0])
    figure = Figure(figsize=(13.8, 7.0))
    navy = "#194f70"
    figure.add_artist(Rectangle((.035, .842), .005, .104, transform=figure.transFigure, color=navy, lw=0))
    figure.text(.052, .904, "Do forecasts preserve relationships between RNA programs?",
                color=navy, weight="bold", size=20)
    figure.text(.052, .847, f"{cohort_label}   ·   {n} double activations   ·   Spearman correlation across gene pairs",
                color=MUTED, size=11.5)
    axis = figure.add_axes((.305, .236, .652, .475))
    cmap = LinearSegmentedColormap.from_list("program_relationship", ["#94492e", "#f8f5ed", "#006d67"])
    cmap.set_bad("#dce1e2")
    image = axis.imshow(np.ma.masked_invalid(rho.to_numpy()), cmap=cmap, vmin=-1, vmax=1,
                        aspect="auto", interpolation="nearest")
    axis.set_yticks(range(len(rho)), [f"{PANEL_LABELS[a]}   ·   {PANEL_LABELS[b]}" for a, b in rho.index],
                    fontsize=11)
    axis.set_xticks(range(len(rho.columns)), list(RELATIONSHIP_SOURCES.values()), fontsize=11)
    axis.tick_params(axis="both", length=0, pad=8)
    axis.xaxis.tick_top()
    for tick in axis.get_xticklabels():
        tick.set_fontweight("bold")
        tick.set_color(navy)
    axis.set_xticks(np.arange(len(rho.columns) - 1) + .5, minor=True)
    axis.set_yticks(np.arange(len(rho) - 1) + .5, minor=True)
    axis.grid(which="minor", color="white", linewidth=2.5)
    axis.tick_params(which="minor", length=0)
    axis.axvline(.5, color="white", linewidth=7)
    for spine in axis.spines.values():
        spine.set_visible(False)
    for i, row in enumerate(rho.to_numpy()):
        for j, value in enumerate(row):
            label = f"{value:+.3f}" if np.isfinite(value) else "undefined"
            axis.text(j, i, label, ha="center", va="center", size=12, weight="bold",
                      color="white" if abs(value) >= .69 else INK)
    bar = figure.add_axes((.5, .152, .28, .016))
    legend = figure.colorbar(image, cax=bar, orientation="horizontal", ticks=[-1, -.5, 0, .5, 1])
    legend.outline.set_visible(False)
    bar.tick_params(length=0, labelsize=8, pad=2)
    figure.text(.052, .044, "Positive values mean the two RNA programs tend to shift together across activations. "
                "Negative values mean they tend to shift oppositely.", size=10.2, color=MUTED)
    return figure
