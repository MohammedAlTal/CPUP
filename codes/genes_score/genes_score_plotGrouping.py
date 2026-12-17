"""Plot the empirical error distributions for the two Norman random-panel controls."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd


def plot_grouping(results_dir, output_dir):
    """Show the fraction of random designs reaching each error alongside the biological forecast."""
    results_dir, output_dir = Path(results_dir), Path(output_dir)
    summary = pd.read_csv(results_dir / "overall.csv").query("weighting == 'pair'").set_index("control", verify_integrity=True)
    scores = pd.read_csv(results_dir / "draw-scores.csv")
    controls = {"same_genes_shuffled": ("Same genes, shuffled", "#BD542D", "-"),
                "matched_random_genes": ("Matched random genes", "#536E83", "--")}
    if set(summary.index) != set(controls) or set(scores.control) != set(controls):
        raise ValueError("Expected scores for both random controls.")
    biological = summary.biological_mae.iloc[0]
    np.testing.assert_allclose(summary.biological_mae, biological, rtol=1e-10, atol=1e-10)
    score_axes = {}
    for control in controls:
        values = scores.loc[scores.control.eq(control)].set_index("draw", verify_integrity=True).sort_index().pair_balanced_mae
        np.testing.assert_array_equal(values.index, np.arange(500))
        np.testing.assert_allclose(values.iloc[0], biological, rtol=1e-10, atol=1e-10)
        score_axes[control] = np.sort(values.iloc[1:].to_numpy())
    xmin = min([biological, *[v[0] for v in score_axes.values()]])
    xmax = max([biological, *[v[-1] for v in score_axes.values()]])
    span = max(xmax - xmin, .005)
    xlim = (xmin - span * .05, xmax + span * .06)
    ink = "#252B2D"
    output_dir.mkdir(parents=True, exist_ok=True)
    style = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": ink,
             "axes.labelcolor": ink, "svg.fonttype": "none", "svg.hashsalt": "norman-gene-partition-v1"}
    with plt.rc_context(style):
        fig = plt.figure(figsize=(8.4, 4.25))
        ax = fig.add_axes([.085, .16, .545, .62])
        key = fig.add_axes([.68, .16, .305, .62])
        fig.text(.043, .925, "Does grouping the same genes improve prediction?", fontsize=16.5, weight="semibold")
        fig.text(.045, .857, "Norman  ·  70 held targets  ·  104 pairs", fontsize=10, color="#566064")
        for control, (_, color, line) in controls.items():
            x = score_axes[control]
            y = np.arange(1, len(x) + 1) / len(x)
            ax.step(np.r_[xlim[0], x, xlim[1]], np.r_[0, y, 1], where="post", color=color,
                    linestyle=line, linewidth=1.9, zorder=3)
        ax.axvline(biological, color=ink, linewidth=1.15, zorder=2)
        ax.plot(biological, 1.015, "v", color=ink, ms=5, clip_on=False, zorder=4)
        ax.set_xlim(xlim)
        ax.set_ylim(-.02, 1.03)
        ax.set_yticks([0, .25, .5, .75, 1])
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_xlabel("Scaled mean absolute error", labelpad=7)
        ax.set_ylabel("Random designs at or below error", labelpad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E3E5E4", linewidth=.6)
        ax.tick_params(length=0, labelsize=9)
        ax.spines[:].set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#AEB3B3")
        key.axis("off")
        key.set_xlim(0, 1)
        key.set_ylim(0, 1)
        key.plot([.055, .055], [.87, .98], lw=1.1, color=ink)
        key.plot(.055, .98, "v", color=ink, ms=4)
        key.text(.135, .925, "Biological panels", fontsize=11.5, weight="semibold", va="center")
        key.text(.135, .81, f"{biological:.4f} error", fontsize=11, va="center")
        key.plot([.02, .95], [.70, .70], color="#D8DCDB", lw=.8)
        key.text(.02, .59, "Mean error  ·  Fits as good or better", fontsize=9.2, weight="semibold", va="center")
        for height, (control, (label, color, line)) in zip((.425, .18), controls.items()):
            row = summary.loc[control]
            key.plot([.02, .135], [height, height], color=color, linestyle=line, lw=2)
            key.text(.17, height, label, fontsize=10.2, va="center", color=color, weight="semibold")
            key.text(.17, height - .088, f"{row.matched_mean_mae:.4f}  ·  {int(row.n_random_as_good)} / {int(row.n_random)}",
                     fontsize=10, va="center")
        for extension in ("svg", "png"):
            fig.savefig(output_dir / f"norman-grouping-control.{extension}", dpi=300, facecolor="white",
                        metadata={"Date": None} if extension == "svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=Path("results/grouping_review"))
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    plot_grouping(args.results_dir, args.output_dir or args.results_dir / "figures")
