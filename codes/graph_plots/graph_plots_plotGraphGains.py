"""Plot paired held-out error reductions from estimating the program graph."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


def plot_graph_gains(comparisons, output_dir):
    """Compare the learned graph with independent programs and matched rewires on a common scale."""
    table = pd.read_csv(comparisons)
    controls = ["real_vs_none", "real_vs_rewired"]
    frame = table.loc[table.comparison.isin(controls)].set_index(
        ["dataset", "model", "comparison"], verify_integrity=True).sort_index()
    if len(frame) != 8:
        raise ValueError("Expected two models, two screens and two controls.")
    colors = {"ridge": "#365C85", "ensemble": "#C57435"}
    labels = {"ridge": "Ridge", "ensemble": "Penalized ensemble"}
    min_x = min(0., frame.ci_low.min())
    max_x = max(0., frame.ci_high.max())
    padding = max(.11 * (max_x - min_x), .0001)
    style = {"font.family": "DejaVu Sans", "text.color": "#243438",
             "svg.hashsalt": "learned-vs-rewired-gains", "svg.fonttype": "none",
             "axes.labelcolor": "#243438", "xtick.color": "#475556", "ytick.color": "#263438"}
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.42), sharex=True, sharey=True)
        fig.subplots_adjust(left=.226, right=.977, bottom=.35, top=.82, wspace=.17)
        for axis, (screen, n_pairs) in zip(axes, [("norman", 104), ("wessels", 136)]):
            axis.set_title(f"{screen.title()} · {n_pairs} pairs", loc="left", pad=8,
                           fontsize=12, fontweight="semibold")
            axis.set_xlim(min_x-padding, max_x+padding)
            axis.set_ylim(1.47, -.47)
            axis.set_axisbelow(True)
            axis.grid(axis="x", color="#E6E9E7", lw=.65)
            axis.axvline(0, color="#546061", lw=.95)
            for model, offset in [("ridge", -.19), ("ensemble", .19)]:
                data = frame.loc[(screen, model)].reindex(controls)
                gains = data.absolute_gain.to_numpy()
                pos = np.arange(2) + offset
                axis.barh(pos, gains, height=.29, color=colors[model], zorder=2)
                axis.hlines(pos, data.ci_low, data.ci_high, color="#233136", lw=1.05, zorder=3)
                for y, lo, hi in zip(pos, data.ci_low, data.ci_high):
                    axis.vlines([lo, hi], y-.055, y+.055, color="#233136", lw=.9, zorder=3)
            axis.spines[["top", "left", "right"]].set_visible(False)
            axis.spines["bottom"].set_color("#A4AAAA")
            axis.tick_params(axis="y", length=0, pad=6)
            axis.tick_params(axis="x", color="#8D9799", labelsize=8.6, length=3)
            axis.xaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
            axis.ticklabel_format(axis="x", style="plain", useOffset=False)
        axes[0].set_yticks(range(2), labels=["Versus no graph", "Versus rewired graphs"])
        fig.text(.606, .172, "Error reduction with the learned graph (standardized MAE)",
                 ha="center", fontsize=9.6)
        fig.legend(handles=[Patch(color=color, label=labels[key]) for key, color in colors.items()],
                   loc="lower center", bbox_to_anchor=(.606, .018), ncols=2, frameon=False, fontsize=9)
        fig.savefig(output_dir / "graph-comparison.png", dpi=300, facecolor="white")
        fig.savefig(output_dir / "graph-comparison.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparisons", type=Path, default=Path("results/cross_panel_graph_review/comparisons.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/cross_panel_graph_review/figures"))
    args = parser.parse_args()
    plot_graph_gains(args.comparisons, args.output_dir)
