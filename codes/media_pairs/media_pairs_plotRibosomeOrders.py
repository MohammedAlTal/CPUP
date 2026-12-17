"""Compare Wessels ribosome-biogenesis RNA across both physical guide orders."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


def plot_ribosome_orders(comparison, order_views, output_dir):
    """Plot the range of four signed cutoff ratios per guide order and reference half."""
    support = pd.read_csv(comparison).set_index("pair_id", verify_integrity=True)
    pairs = support.loc[support["pooled_eligible"]].sort_values(["target_a", "target_b"])
    measured = pairs.index[pairs["order_eligible"]]
    expected = pd.MultiIndex.from_product(
        [measured, [1, 2], ["A", "B"]], names=["pair_id", "guide_order", "parent_half"]
    )
    views = pd.read_csv(order_views).set_index(expected.names, verify_integrity=True)
    if set(views.index) != set(expected) or not len(expected):
        raise ValueError("Each order-eligible pair must have both orders and both reference halves.")
    limits = views[["min_ratio", "max_ratio"]].to_numpy()
    if not np.isfinite(limits).all() or (limits[:, 0] > limits[:, 1]).any():
        raise ValueError("Each view needs an ordered, finite cutoff-ratio range.")

    ink, secondary = "#243239", "#54656B"
    colors = {"A": "#A34924", "B": "#176A78"}
    half_offset = {"A": -.145, "B": .145}
    region = "#EEF0ED"
    style = {"font.family": "DejaVu Sans", "font.size": 9, "text.color": ink,
             "axes.labelcolor": ink, "xtick.color": secondary, "ytick.color": ink,
             "svg.fonttype": "none", "svg.hashsalt": "mediator-order-ranges"}
    n = len(pairs)
    xmin = min(-1., limits[:, 0].min())
    xmax = max(1., limits[:, 1].max())
    pad = .045 * (xmax - xmin)
    rows = np.arange(n)
    ticks = MaxNLocator(nbins=6, integer=True, min_n_ticks=3).tick_values(xmin-pad, xmax+pad)
    ticks = ticks[(ticks >= xmin-pad) & (ticks <= xmax+pad)]
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(style):
        fig = plt.figure(figsize=(8.9, 1.5 + .36*n), facecolor="white")
        grid = fig.add_gridspec(1, 6, width_ratios=[3.3, .52, .25, 3.3, .52, .7],
                                left=.18, right=.983, bottom=.20, top=.905, wspace=.035)
        for order, column in [(1, 0), (2, 3)]:
            measure = fig.add_subplot(grid[0, column])
            cells = fig.add_subplot(grid[0, column+1], sharey=measure)
            measure.set_ylim(n-.45, -.55)
            measure.set_xlim(xmin-pad, xmax+pad)
            measure.axvspan(-1, 1, color=region, lw=0, zorder=0)
            for cutoff in [-1, 1]:
                measure.axvline(cutoff, color="#8E9A95", linewidth=.9, ls=(0, (3, 3)), zorder=1)
            measure.axvline(0, color="#C1CAC5", lw=.65, zorder=1)
            for line in rows[:-1]+.5:
                measure.axhline(line, color="#DDE3E1", lw=.45, zorder=1)
            names = [f"{a} + {b}" for a, b in zip(pairs.target_a, pairs.target_b)]
            measure.set_yticks(rows, labels=names)
            measure.tick_params(axis="y", length=0, pad=8, labelleft=(order == 1), labelsize=9.5)
            if order == 1:
                for label, pair_id in zip(measure.get_yticklabels(), pairs.index):
                    if pair_id == "MED22+MED24":
                        label.set_weight("bold")
            measure.set_xticks(ticks)
            measure.tick_params(axis="x", labelsize=8.3, length=2.5, pad=4, color="#98A49F")
            measure.spines[["top", "left", "right"]].set_visible(False)
            measure.spines["bottom"].set_color("#A6B0AB")
            order_title = "Left target first" if order == 1 else "Right target first"
            measure.set_title(order_title, fontsize=10.7, weight="semibold", loc="left", pad=9)
            cells.set_title("Cells", fontsize=8.4, color=secondary, pad=10)
            cells.axis("off")
            for row, (pair_id, pair) in enumerate(pairs.iterrows()):
                count = int(pair[f"order_{order}_cells"])
                cells.text(.5, row, f"{count:,}", ha="center", va="center", fontsize=8.5,
                           color=secondary, transform=cells.get_yaxis_transform())
                if not pair["order_eligible"]:
                    measure.text(.5, row, "—", ha="center", va="center", fontsize=10, color=secondary,
                                 transform=measure.get_yaxis_transform(),
                                 bbox={"facecolor": "white", "edgecolor": "none", "pad": .4})
                    continue
                for half, dy in half_offset.items():
                    view = views.loc[(pair_id, order, half)]
                    if int(view.double_cells) != count:
                        raise ValueError(f"Conflicting cell counts for {pair_id} order {order}.")
                    marker = "|" if half == "A" else "o"
                    size = 4.9 if half == "A" else 2.7
                    y = row+dy
                    measure.plot([view.min_ratio, view.max_ratio], [y, y], color=colors[half],
                                 lw=1.7, marker=marker, markersize=size, markeredgewidth=1.15,
                                 solid_capstyle="butt", zorder=3,
                                 gid=f"range_{pair_id.replace('+', '_')}_order{order}_{half}")
        passes = fig.add_subplot(grid[0, 5], sharey=measure)
        passes.set_title("Above", fontsize=9, color=ink, weight="semibold", pad=9.5)
        passes.axis("off")
        counts = views.min_ratio.gt(1).groupby(level="pair_id").sum()
        for row, pair_id in enumerate(pairs.index):
            label = f"{counts[pair_id]}/4" if pair_id in counts else "—"
            passes.text(.5, row, label, ha="center", va="center", fontsize=9,
                        weight="bold" if label == "4/4" else "normal",
                        color=ink if label != "—" else secondary,
                        transform=passes.get_yaxis_transform())
        fig.text(.575, .107, "Ribosome-biogenesis RNA departure from addition (cutoff units)",
                 fontsize=10, ha="center")
        handles = [
            Line2D([0, 1], [0, 0], color=colors["A"], lw=1.7, marker="|", ms=5, label="Reference half A"),
            Line2D([0, 1], [0, 0], color=colors["B"], lw=1.7, marker="o", ms=2.7, label="Reference half B"),
            Patch(facecolor=region, edgecolor="#9BA69E", linewidth=.6, label="Within ±1 cutoff"),
            Line2D([0], [0], color=secondary, lw=0, marker="$—$", ms=7, label="Order comparison unavailable"),
        ]
        fig.legend(handles=handles, ncol=4, frameon=False, fontsize=8.3,
                   loc="lower center", bbox_to_anchor=(.52, .013),
                   handlelength=1.7, handletextpad=.55, columnspacing=1.35)
        fig.savefig(output_dir / "ribosome-by-guide-order.png", dpi=300)
        fig.savefig(output_dir / "ribosome-by-guide-order.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison", type=Path, default=Path("results/mediator_pairs/pair-comparison.csv"))
    parser.add_argument("--order-views", type=Path, default=Path("results/mediator_pairs/order-views.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/mediator_pairs/figures"))
    args = parser.parse_args()
    plot_ribosome_orders(args.comparison, args.order_views, args.output_dir)
