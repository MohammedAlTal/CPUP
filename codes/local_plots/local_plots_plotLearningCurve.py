"""Plot accuracy at matched local training budgets for the original measured panel."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from ..local_adaptation.budgets import BUDGETS


def plot_learning_curve(curves_path, output_dir):
    """Draw the full learning curves and the error range near the recovery targets."""
    curves_path = Path(curves_path)
    data = pd.read_csv(curves_path, dtype={"budget": str})
    recovery = pd.read_csv(curves_path.with_name("recovery.csv"), dtype={
        "budget": str, "first_sustained_budget": str, "first_supported_budget": str})
    recovery = recovery.loc[recovery.assay.eq("original") & recovery.budget.eq("full")].set_index(
        ["source", "destination"], verify_integrity=True)
    directions = [("norman", "wessels", "knockdown"), ("wessels", "norman", "activation")]
    models = ["adapted", "local", "addition"]
    primary = data.loc[data.assay.eq("original") & data.model.isin(models)].set_index(
        ["source", "destination", "model", "budget"], verify_integrity=True).sort_index()
    expected = [(s, d, m, b) for s, d, _ in directions for m in models for b in BUDGETS]
    if set(primary.index) != set(expected):
        raise ValueError("Missing a registered budget, transfer direction or matched model.")
    metrics = primary[["mae", "subset_p10", "subset_p90"]]
    if (not np.isfinite(metrics).all().all() or metrics.lt(0).any().any()
            or (metrics.subset_p10 > metrics.subset_p90).any()):
        raise ValueError("Invalid errors or draw quantiles for the learning curve.")

    ink, muted = "#182f36", "#52676d"
    adapted, local, raw, target = "#b34f2c", "#116e79", "#414749", "#867544"
    style = {"font.family": "DejaVu Sans", "text.color": ink, "axes.labelcolor": ink,
             "xtick.color": muted, "ytick.color": muted, "svg.fonttype": "none",
             "svg.hashsalt": "local-double-adaptation-learning-curves"}
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    near = [b for b in BUDGETS if b != "full" and 32 <= int(b) <= 64]
    with plt.rc_context(style):
        fig = plt.figure(figsize=(10.9, 6.8))
        grid = fig.add_gridspec(2, 2, left=.083, right=.975, bottom=.143, top=.755,
                                hspace=.70, wspace=.16, height_ratios=[1.5, 1])
        fig.text(.033, .966, "Learning from local double perturbations", fontsize=17,
                 fontweight="semibold", va="top")
        handles = [
            Line2D([], [], color=adapted, marker="o", ms=4.6, lw=2, label="Adapted"),
            Line2D([], [], color=local, marker="s", markerfacecolor="white", ms=5.4,
                   lw=2, label="Local only"),
            Line2D([], [], color=raw, lw=1.5, ls=(0, (5, 3)), label="Raw addition"),
            Line2D([], [], color=target, lw=1.6, ls=(0, (1, 2)), label="90% recovery target"),
        ]
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(.025, .908), frameon=False,
                   ncols=4, handletextpad=.6, columnspacing=1.9, handlelength=2.2, fontsize=9.9)
        lo, hi = metrics.to_numpy().min(), metrics.to_numpy().max()
        for column, (source, destination, perturbation) in enumerate(directions):
            frame = primary.loc[(source, destination)]
            summary = recovery.loc[(source, destination)]
            curves = {model: frame.loc[model].loc[list(BUDGETS)] for model in models}
            if frame.n_pairs.nunique() != 1 or not np.allclose(curves["addition"].mae,
                                                              curves["addition"].mae.iloc[0]):
                raise ValueError("All budgets must use the same held-out pairs and raw addition.")
            full = curves["local"].loc["full"]
            sizes = [int(full.n_local_min), int(full.n_local_max)]
            full_label = str(sizes[0]) if sizes[0] == sizes[1] else f"{sizes[0]}–{sizes[1]}"
            raw_error = curves["addition"].mae.iloc[0]
            goal = summary.target_mae
            np.testing.assert_allclose(goal, .1 * curves["adapted"].iloc[0].mae + .9 * full.mae)
            main = fig.add_subplot(grid[0, column])
            zoom = fig.add_subplot(grid[1, column])
            main.set_title(f"{source.title()} → {destination.title()}", loc="left",
                           pad=13, fontsize=13.1, fontweight="semibold")
            main.text(1, 1.06, f"{int(full.n_pairs)} {perturbation} pairs", transform=main.transAxes,
                      ha="right", va="bottom", color=muted, fontsize=9)
            tested = list(BUDGETS)
            main.axhline(raw_error, lw=1.4, color=raw, ls=(0, (5, 3)))
            for axis, budgets in [(main, tested), (zoom, near)]:
                # The overview separates all sampled budgets. The detail shows eight-pair steps.
                x = np.arange(len(budgets))
                axis.axhline(goal, color=target, lw=1.5, ls=(0, (1, 2)))
                for model, color, marker in [("local", local, "s"), ("adapted", adapted, "o")]:
                    view = curves[model].loc[budgets]
                    axis.fill_between(x, view.subset_p10, view.subset_p90,
                                      lw=0, color=color, alpha=.13, zorder=1)
                    square = model == "local"
                    axis.plot(x, view.mae, color=color, lw=1.8, marker=marker,
                              ms=5.7 if square else 4.4, markerfacecolor="white" if square else color,
                              markeredgecolor=color if square else "white", markeredgewidth=.8 if square else .45,
                              zorder=3)
                labels = [f"All\n{full_label}" if b == "full" else b for b in budgets]
                axis.set_xticks(x, labels, fontsize=9)
                axis.set_xlim(-.17, x[-1] + .20)
                axis.set_axisbelow(True)
                axis.grid(axis="y", color="#e1e7e5", lw=.7)
                axis.tick_params(axis="x", length=3, width=.65, pad=4)
                axis.tick_params(axis="y", length=0, pad=5, labelsize=9)
                axis.spines[["left", "right", "top"]].set_visible(False)
                axis.spines["bottom"].set_color("#a4b2b3")
            main.set_ylim(lo - .05 * (hi-lo), hi + .045 * (hi-lo))
            main.yaxis.set_major_locator(MaxNLocator(nbins=5))
            # The overview includes addition; the close-up covers the two fitted models around the target.
            subset = pd.concat([curves[m].loc[near] for m in ["adapted", "local"]])
            zoom_lo = min(goal, subset.subset_p10.min(), subset.mae.min())
            zoom_hi = max(goal, subset.subset_p90.max(), subset.mae.max())
            padding = max(.003, .09 * (zoom_hi - zoom_lo))
            zoom.set_ylim(zoom_lo - padding, zoom_hi + padding)
            zoom.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
            zoom.set_title("Detail · 32–64 local doubles", loc="left", fontsize=10, pad=9)
            first, supported = summary.first_sustained_budget, summary.first_supported_budget
            zoom.text(1, 1.06, f"First recovery  {first}    ·    95% support  {supported}",
                      transform=zoom.transAxes, ha="right", va="bottom", fontsize=8.4, color=muted)
            if column == 0:
                main.set_ylabel("Standardized mean absolute error", fontsize=10)
                zoom.set_ylabel("Error (detail)", fontsize=10)
            zoom.set_xlabel("Local doubles used for training", fontsize=9.7, labelpad=6)
        fig.text(.033, .035, "Shading spans the middle 80% of training draws.", fontsize=8.7, color=muted)
        fig.text(.975, .035, "Glycolysis + G1/S   ·   30 hidden programs", ha="right", fontsize=8.7, color=muted)
        fig.savefig(output / "learning-curve.png", dpi=300, facecolor="white")
        fig.savefig(output / "learning-curve.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--curves", type=Path, default=Path("results/local_adaptation/curves.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/local_adaptation/figures"))
    args = parser.parse_args()
    plot_learning_curve(args.curves, args.output_dir)
