"""Plot how the biological ridge compares with randomly reassigned genes on held targets."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd


def plot_target_holdout(results_dir, output_dir):
    """Show matched random errors, the held-target biological result, and the pair-fold reference."""
    results_dir, output_dir = Path(results_dir), Path(output_dir)
    scores = pd.read_csv(results_dir / "overall.csv").set_index("weighting")
    bridge = pd.read_csv(results_dir / "bridge.csv").iloc[0]
    draws = pd.read_csv(results_dir / "draw-scores.csv").set_index("draw")
    primary = scores.loc["pair"]
    comparison = draws.pair_balanced_mae
    controls = comparison.loc[comparison.index > 0].to_numpy()
    if (len(scores) != 2 or len(controls) != int(primary.n_random)
            or not np.isclose(comparison.loc[0], primary.biological_mae)
            or not np.isclose(controls.mean(), primary.matched_mean_mae)):
        raise ValueError("Archived draws must align with the summary for the biological fit and all matched controls.")
    ink, muted = "#2C2C29", "#706C66"
    control_fill, control_edge = "#CBD0CA", "#9CA49C"
    biology, bridge_fill = "#9C422E", "#85817B"
    style = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": ink, "axes.labelcolor": ink,
             "xtick.color": ink, "ytick.color": ink, "svg.fonttype": "none", "svg.hashsalt": "norman-target-ridge"}
    with plt.rc_context(style):
        fig, (left, right) = plt.subplots(1, 2, figsize=(9., 3.9), gridspec_kw={"width_ratios":[1.25, 1.]})
        fig.subplots_adjust(left=.085, right=.95, top=.72, bottom=.19, wspace=.59)
        fig.text(.026, .94, "Co-response ridge on held-out Norman targets", fontsize=17, fontweight="semibold")
        fig.text(.026, .86, f"{int(primary.n_targets)} targets   ·   {int(primary.n_pairs)} pairs   ·   {int(primary.n_programs)} RNA scores",
                 fontsize=10, color=muted)
        counts, edges = np.histogram(controls, bins="fd")
        left.stairs(counts, edges, fill=True, facecolor=control_fill, edgecolor=control_edge, linewidth=1.)
        ymax = max(counts.max(), 1)
        lo = min(primary.biological_mae, controls.min())
        hi = max(primary.biological_mae, controls.max())
        width = max(.005, hi - lo)
        left.set_xlim(lo-width*.12, hi+width*.12)
        left.set_ylim(0, 1.36*ymax)
        left.vlines(primary.biological_mae, 0, 1.03*ymax, color=biology, lw=2.2)
        side = "left" if primary.biological_mae < (lo + hi) / 2 else "right"
        left.annotate(f"Biological  {primary.biological_mae:.3f}", (primary.biological_mae, ymax*1.06),
                      textcoords="offset points", xytext=(0, 2), ha=side, va="bottom", color=biology,
                      fontweight="semibold", fontsize=9.5)
        left.set_title("Target holdout  ·  equal pairs", fontsize=11, fontweight="semibold", loc="left", pad=15)
        left.legend(handles=[Patch(facecolor=control_fill, edgecolor=control_edge,
                                   label=f"{len(controls)} matched random  ·  mean {primary.matched_mean_mae:.3f}")],
                    loc="upper left", bbox_to_anchor=(-.016, 1.065), frameon=False, borderpad=0,
                    fontsize=9.1, handlelength=1.25)
        left.set_xlabel("Scaled mean absolute error", labelpad=8)
        left.set_ylabel("Random assignments", labelpad=5)
        left.xaxis.set_major_locator(MaxNLocator(4))
        left.yaxis.set_major_locator(MaxNLocator(4, integer=True))
        left.grid(axis="y", color="#E9E7E0", linewidth=.7)
        right.set_title("Gain over matched random", fontsize=11, fontweight="semibold", loc="left", pad=15)
        labels = ["Pair holdout\n(equal pairs)", "Target holdout\n(equal pairs)", "Target holdout\n(equal targets)"]
        values = np.asarray([bridge.gain_pct, primary.gain_pct, scores.loc["target", "gain_pct"]])
        y = np.arange(len(values))
        right.barh(y, values, height=.43, color=[bridge_fill, biology, biology], zorder=2)
        right.axvline(0, color=muted, lw=.9)
        right.set_yticks(y, labels, fontsize=9.2)
        right.set_ylim(2.57, -.53)
        min_gain, max_gain = min(0., values.min()), max(0., values.max())
        span = max(max_gain-min_gain, 1.)
        right.set_xlim(min_gain - (.27*span if min_gain < 0 else .02*span),
                       max_gain + (.29*span if max_gain > 0 else .02*span))
        for yy, val in zip(y, values):
            dx = 4 if val >= 0 else -4
            right.annotate(f"{val:+.2f}%", (val, yy), xytext=(dx,0), textcoords="offset points",
                           ha="left" if val>=0 else "right", va="center", fontsize=9.1, fontweight="semibold")
        right.xaxis.set_major_locator(MaxNLocator(4, steps=[1, 2, 2.5, 5, 10]))
        right.xaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0 if span >= 1.5 else 1))
        right.set_xlabel("Error reduction", labelpad=8)
        right.grid(axis="x", color="#E9E7E0", linewidth=.7)
        for ax in (left, right):
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0)
            ax.set_axisbelow(True)
        output_dir.mkdir(parents=True, exist_ok=True)
        for ext in ("png", "svg"):
            fig.savefig(output_dir / f"norman-whole-target-ridge.{ext}", dpi=300, facecolor="white",
                        metadata={"Date": None} if ext == "svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=Path("results/target_holdout_review"))
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    plot_target_holdout(args.results_dir, args.output_dir or args.results_dir / "figures")
