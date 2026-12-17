import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import INK, MUTED, PANEL_LABELS


def plot_marker_program_context(correlations: pd.DataFrame, panel: dict, primary_ids: list[str]) -> Figure:
    """Draw a labeled marker-by-program map of signed correlations across single activations."""
    data = correlations.loc[correlations["descriptive_panel"].eq(panel["id"])]
    values = data.pivot(index="marker", columns="primary_panel", values="spearman").loc[panel["markers"], primary_ids]
    n_targets = int(data["n_targets"].iloc[0])
    navy = "#194f70"
    scale = LinearSegmentedColormap.from_list("marker_program_sign", ["#9a5136", "#fffdf9", "#246c75"], N=257)
    scale.set_bad("#e5e7e9")
    norm = Normalize(-1, 1)
    figure = Figure(figsize=(12.0, 6.7))
    figure.add_artist(Rectangle((0.036, 0.844), 0.006, 0.105, transform=figure.transFigure,
                                facecolor=navy, edgecolor="none"))
    figure.text(0.053, 0.909, panel["name"], color=navy, size=21, weight="bold", va="center")
    figure.text(0.053, 0.854, f"Exploratory correlations of individual markers with four primary programs across {n_targets} single activations",
                fontsize=12, color=MUTED, va="center")
    axis = figure.add_axes((0.178, 0.264, 0.761, 0.438))
    tiles = values.to_numpy()
    grid = axis.pcolormesh(tiles, cmap=scale, norm=norm, edgecolors="white", linewidth=2.0)
    axis.set(xlim=(0, len(primary_ids)), ylim=(len(values), 0))
    axis.set_xticks(np.arange(len(primary_ids)) + 0.5, labels=[PANEL_LABELS[k] for k in primary_ids],
                    size=12, weight="bold")
    axis.set_yticks(np.arange(len(values)) + 0.5, labels=values.index, size=12, weight="bold")
    axis.xaxis.tick_top()
    axis.tick_params(length=0, pad=9)
    axis.spines[:].set_visible(False)
    for (i, j), rho in np.ndenumerate(tiles):
        text = f"{rho:+.3f}" if np.isfinite(rho) else "Undefined"
        color = "white" if abs(rho) >= 0.68 else INK
        axis.text(j + 0.5, i + 0.5, text, color=color, size=13.5, weight="bold", ha="center", va="center")
    legend = figure.colorbar(grid, cax=figure.add_axes((0.322, 0.175, 0.38, 0.022)), orientation="horizontal",
                             ticks=[-1, -0.5, 0, 0.5, 1])
    legend.set_ticklabels(["−1", "−0.5", "0", "+0.5", "+1"])
    legend.ax.tick_params(length=0, pad=3, labelsize=9.5)
    legend.outline.set_visible(False)
    figure.text(0.302, 0.186, "Opposite ranks", color="#9a5136", va="center", ha="right", size=11)
    figure.text(0.722, 0.186, "Similar ranks", color="#246c75", va="center", size=11)
    figure.text(0.053, 0.064, "Each cell gives Spearman ρ. A positive value means targets with larger shifts "
                "in the named gene also tend to have larger shifts in the program.", va="center", size=9.9, color=MUTED)
    return figure
