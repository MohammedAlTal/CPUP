"""Plot measured-panel gains and the destination-training comparison for both transfer directions."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd

from ..rotation_visuals.panel_labels import GROUPS


def plot_transfer(scores_path, output_dir):
    """Display signed relative differences on their full observed scales, with one column per assay and direction."""
    data = pd.read_csv(scores_path)
    directions = [("norman", "wessels"), ("wessels", "norman")]
    assays = ["original", "cell_cycle"]
    groups = list(GROUPS)
    included = (data.scaling.eq("screen_singles") & data.model.eq("ensemble")
                & data.assay.isin(assays) & data.endpoint_group.isin(groups))
    rows = data.loc[included].set_index(["source", "destination", "assay", "endpoint_group"], verify_integrity=True)
    if len(rows) != 24:
        raise ValueError("Expected two source screens, two measured assays and six hidden groups.")
    columns = [(src, dst, assay) for src, dst in directions for assay in assays]
    keys = [(src, dst, assay, group) for group in groups for src, dst, assay in columns]
    means = rows.reindex(keys)[["transfer_parent_mae", "transfer_measured_mae", "local_measured_mae"]]
    if not np.isfinite(means).all().all() or (means <= 0).any().any():
        raise ValueError("All frozen transfer and local comparisons need positive, finite errors.")
    parents, transfer, local = means.to_numpy().T
    panels = [
        (100 * (parents - transfer) / parents, "Gain from measuring the panel",
         "Error reduction vs. parent-only transfer (%)", True),
        (100 * (transfer - local) / local, "Cost of cross-screen training",
         "Extra error vs. destination-trained model (%)", False)
    ]
    palette = LinearSegmentedColormap.from_list(
        "error_improvement", ["#914528", "#d9ad94", "#faf9f3", "#7dbbb4", "#10575e"])
    cost_palette = LinearSegmentedColormap.from_list("excess_error", ["#faf9f3", "#d9ad94", "#914528"])
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    style = {"font.family":"DejaVu Sans", "text.color":"#182e34", "ytick.color":"#253942",
             "xtick.color":"#253942", "svg.fonttype":"none", "svg.hashsalt":"screen-transfer-heatmap"}
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 2, figsize=(11.2, 5.7), sharey=True)
        fig.subplots_adjust(left=.184, right=.982, top=.693, bottom=.16, wspace=.14)
        fig.text(.018, .944, "Predicting hidden cell programs across screens", fontsize=15.0, weight="bold")
        fig.text(.018, .904, "Norman · K562 activation · 104 pairs      |      Wessels · THP-1 knockdown · 136 pairs",
                 fontsize=9.4, color="#48616a")
        fig.text(.982, .944, "Penalized ensemble", fontsize=9.6, color="#48616a", ha="right")
        for ax, (values, title, subtitle, positive_better) in zip(axes, panels):
            x = values.reshape(len(groups), len(columns))
            bound = max(1., np.ceil(np.abs(x).max()))
            norm = Normalize(-bound, bound)
            cmap = palette if positive_better else palette.reversed()
            if not positive_better and x.min() >= 0:
                norm = Normalize(0, bound)
                cmap = cost_palette
            artist = ax.imshow(x, cmap=cmap, norm=norm, aspect="auto", interpolation="nearest")
            left = ax.get_position().x0
            fig.text(left, .841, title, weight="semibold", fontsize=12.0)
            fig.text(left, .805, subtitle, fontsize=9.2, color="#48616a")
            for j, direction in enumerate(["Norman → Wessels", "Wessels → Norman"]):
                ax.text(.25 + .5*j, 1.085, direction, transform=ax.transAxes, ha="center",
                        fontsize=9.4, fontweight="semibold")
            ax.set_xticks(range(4), labels=["Glycolysis + G1/S", "E2F + G2/M"]*2, fontsize=7.8)
            ax.xaxis.tick_top()
            ax.tick_params(axis="both", which="both", length=0, pad=4)
            ax.set_yticks(range(len(groups)), labels=["Cell cycle & DNA repair", "Respiration & mitochondria",
                           "Metabolism", "RNA & translation", "Stress response", "Degradation"], fontsize=9.7)
            ax.set_xticks(np.arange(-.5, len(columns)), minor=True)
            ax.set_yticks(np.arange(-.5, len(groups)), minor=True)
            ax.grid(which="minor", color="white", lw=1.4)
            ax.axvline(1.5, color="white", lw=4.7)
            ax.spines[:].set_visible(False)
            for row, col in np.ndindex(x.shape):
                value = x[row, col]
                label = "0.0" if abs(value) < .05 else f"{value:+.1f}".replace("-", "−")
                rgb = cmap(norm(value))[:3]
                dark = np.dot([.213, .715, .072], rgb) < .51
                ax.text(col, row, label, ha="center", va="center", fontsize=10.2,
                        color="white" if dark else "#203238")
            scale_ax = fig.add_axes([left, .075, .13, .017])
            bar = fig.colorbar(artist, cax=scale_ax, orientation="horizontal", ticks=np.linspace(norm.vmin, norm.vmax, 3))
            bar.outline.set_visible(False)
            bar.ax.tick_params(length=2, width=.6, labelsize=7.4, pad=2)
            fig.text(left+.142,.082, "Higher is better" if positive_better else "Lower is better",
                     fontsize=8.6, va="center", color="#415b60")
        fig.savefig(out / "cross-screen-transfer.png", dpi=270, facecolor="white")
        fig.savefig(out / "cross-screen-transfer.svg", metadata={"Date":None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", type=Path, default=Path("results/screen_transfer_review/group-transfer.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/screen_transfer_review/figures"))
    args = parser.parse_args()
    plot_transfer(args.scores, args.output_dir)
