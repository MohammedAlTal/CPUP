import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.figure import Figure

from .response_figure_style import MUTED


def plot_single_response_heatmap(responses: pd.DataFrame, panels: dict) -> Figure:
    """Display all primary program scores on a common symmetric scale in alphabetical target order."""
    ids = [p["id"] for p in panels["panels"] if p["role"] == "primary"]
    short_names = {"g1s_replication": "G1/S", "mhci_loading": "MHC-I",
                   "glycolytic_enzymes": "Glycolytic", "erythroid_output": "Erythroid"}
    primary = responses.loc[responses["role"].eq("primary")]
    matrix = primary.pivot(index="target", columns="panel_id", values="score").sort_index().loc[:, ids]
    if not np.isfinite(matrix.to_numpy()).all():
        raise ValueError("The single-activation heatmap requires a complete, finite target-by-panel matrix.")
    cmap = LinearSegmentedColormap.from_list(
        "cdse_response", ["#244e80", "#75a8c5", "#f8f8f6", "#df957c", "#933626"], N=256,
    )
    limit = max(0.1, float(np.abs(matrix.to_numpy()).max()))
    norm = Normalize(vmin=-limit, vmax=limit)
    figure = Figure(figsize=(12.8, 10.1))
    figure.subplots_adjust(left=0.09, right=0.98, top=0.862, bottom=0.14, wspace=0.46)
    figure.text(0.046, 0.951, "Single-activation responses across K562 programs", fontsize=20, weight="bold",
                color="#194f70")
    figure.text(0.046, 0.916, f"Find each of the {len(matrix)} targets alphabetically across three blocks. "
                "Read across its row to compare the four program scores.", color=MUTED, fontsize=10.5)
    for axis, indexes in zip(figure.subplots(1, 3), np.array_split(np.arange(len(matrix)), 3), strict=True):
        block = matrix.iloc[indexes]
        squares = axis.pcolormesh(block.to_numpy(), cmap=cmap, norm=norm, edgecolors="white", linewidth=0.48)
        axis.set(xlim=(0, len(ids)), ylim=(len(block), 0))
        axis.set_xticks(np.arange(len(ids)) + 0.5, labels=[short_names[p] for p in ids], fontsize=9, weight="bold")
        axis.set_yticks(np.arange(len(block)) + 0.5, labels=block.index, fontsize=8)
        axis.xaxis.tick_top()
        axis.tick_params(which="both", length=0, pad=4)
        axis.spines[:].set_visible(False)
    bar = figure.colorbar(squares, cax=figure.add_axes((0.32, 0.073, 0.40, 0.013)), orientation="horizontal")
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9, length=2)
    bar.set_label("Mean marker log₂ shift relative to lane-matched S controls", fontsize=10, labelpad=5)
    figure.text(0.304, 0.080, "Lower than controls", ha="right", va="center", fontsize=10, color="#244e80")
    figure.text(0.736, 0.080, "Higher than controls", ha="left", va="center", fontsize=10, color="#933626")
    return figure
