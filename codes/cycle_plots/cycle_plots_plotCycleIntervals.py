"""Show prediction gains and the seven programs' contributions to group recovery."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .plot_cycle_recovery import PROGRAMS


def plot_cycle_intervals(curves_path, influence_path, output_dir):
    """Plot paired error contrasts, signed mean contributions and group variance shares on separate axes."""
    curves = pd.read_csv(curves_path, dtype={"budget": str})
    influences = pd.read_csv(influence_path, dtype={"budget": str})
    keys = ["mean_contribution", "variance_share_pct"]
    curves = curves.loc[curves.assay.eq("original") & curves.budget.eq("full")].set_index("panel_id", verify_integrity=True)
    influences = influences.loc[influences.assay.eq("original") & influences.budget.eq("full")].set_index(
        "panel_id", verify_integrity=True)
    if set(curves.index) != set(PROGRAMS) or set(influences.index) != set(PROGRAMS):
        raise ValueError("The comparison must include all seven hidden RNA programs.")
    values = curves.join(influences[keys]).sort_values("variance_share_pct", ascending=False)
    np.testing.assert_allclose(values.variance_share_pct.sum(), 100, atol=1e-6)
    np.testing.assert_allclose(values.mean_contribution.sum(), influences.group_margin, atol=1e-9)
    y = np.arange(len(values))
    ink, slate, amber = "#302E2B", "#393633", "#BA6222"
    style = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": ink, "axes.labelcolor": ink,
             "xtick.color": "#69645E", "svg.fonttype": "none", "svg.hashsalt": "cdse-cycle-intervals"}
    with plt.rc_context(style):
        fig = plt.figure(figsize=(11.8, 5.15))
        fig.suptitle("Norman cell cycle and DNA repair", x=.035, y=.965, ha="left", fontsize=17, weight="semibold")
        grid = fig.add_gridspec(1, 4, left=.035, right=.977, top=.785, bottom=.16, wspace=.14,
                                width_ratios=[2.1, 3.15, 1.9, 1.55])
        names, gain, mean, variance = [fig.add_subplot(grid[0, i]) for i in range(4)]
        for axis in fig.axes:
            axis.set_ylim(len(y)-.4, -.6)
            axis.set_yticks([])
            axis.spines[:].set_visible(False)
            axis.tick_params(axis="x", length=0, labelsize=8.6)
        names.axis("off")
        display_names = dict(PROGRAMS, dna_replication_fork="DNA replication fork",
                             kinetochore_spindle_checkpoint="Kinetochore / spindle checkpoint")
        for row, panel in enumerate(values.index):
            names.text(0, row, display_names[panel], va="center", fontsize=9.6)
        gain.axvline(0, lw=1, color="#B9B4AE", zorder=0)
        legends = []
        for column, label, color, offset, marker in [("addition", "Raw addition", amber, -.17, "o"),
                                                     ("local", "Local only", slate, .17, "s")]:
            prefix = f"adapted_minus_{column}"
            estimate = -values[prefix].to_numpy()
            lower = -values[prefix + "_ci_high"].to_numpy()
            upper = -values[prefix + "_ci_low"].to_numpy()
            if not np.isfinite(np.column_stack((estimate, lower, upper))).all() or (lower > upper).any():
                raise ValueError("Invalid paired model contrast.")
            gain.hlines(y + offset, lower, upper, color=color, lw=1.65)
            gain.scatter(estimate, y + offset, c=color, s=28, marker=marker, zorder=3,
                         edgecolors="white", linewidths=.4)
            legends.append(Line2D([], [], color=color, marker=marker, markersize=4.5, label=label, lw=1.6))
        gain.set_title("Error reduction with adaptation", fontsize=10.8, weight="semibold", pad=12)
        gain.set_xticks([0, .1, .2, .3], ["0", "0.1", "0.2", "0.3"])
        gain.set_xlabel("Standardized MAE reduction (95% CI)", fontsize=9.1, labelpad=8)
        fig.legend(handles=legends, loc="upper right", bbox_to_anchor=(.978, .95), frameon=False, ncols=2,
                    handlelength=1.7, borderaxespad=0, columnspacing=1.1, handletextpad=.45, fontsize=9.2)
        mean.axvline(0, lw=.9, color="#B9B4AE", zorder=0)
        for row, value in enumerate(values.mean_contribution):
            color = "#6B2E4B" if value < 0 else "#59664A"
            mean.hlines(row, 0, value, color=color, lw=2)
            mean.scatter(value, row, s=24, color=color, zorder=3)
            mean.annotate(f"{value:+.4f}".replace("-", "−"), (value, row), (0, 8), textcoords="offset points",
                          ha="center", fontsize=8.0, color=color)
        mean.margins(x=.18)
        mean.set_title("Mean margin", fontsize=10.8, weight="semibold", pad=12)
        mean.set_xlabel("Contribution to group margin", fontsize=9.1, labelpad=8)
        mean.set_xticks([0], ["0"])
        variance.barh(y, values.variance_share_pct, color="#87664F", height=.44)
        for row, value in enumerate(values.variance_share_pct):
            variance.annotate(f"{value:.1f}%", (value, row), (3, 0), textcoords="offset points",
                              va="center", fontsize=9, color="#624B3A")
        variance.set_xlim(0, values.variance_share_pct.max() * 1.3)
        variance.set_xticks([0, 10, 20])
        variance.set_title("Variance share", fontsize=10.8, weight="semibold", pad=12)
        variance.set_xlabel("Group variance (%)", fontsize=9.1, labelpad=8)
        output = Path(output_dir)
        output.mkdir(parents=True, exist_ok=True)
        for ext in ("png", "svg"):
            fig.savefig(output / f"norman-cycle-intervals.{ext}", dpi=300, facecolor="white",
                        metadata={"Date": None} if ext == "svg" else None)
        plt.close(fig)


if __name__ == "__main__":
    base = Path("results/cycle_adaptation")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--curves", type=Path, default=base / "program-curves.csv")
    cli.add_argument("--influence", type=Path, default=base / "program-influence.csv")
    cli.add_argument("--output-dir", type=Path, default=base / "figures")
    args = cli.parse_args()
    plot_cycle_intervals(args.curves, args.influence, args.output_dir)
