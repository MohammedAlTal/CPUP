"""Draw the four parent-direction and observed-double error groups from the released summary."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_direction_errors(summary_path: Path, output_dir: Path, checks_path: Path) -> None:
    """Plot error in all four directional groups and test the opposite/above result in disjoint cells."""
    summary = pd.read_csv(summary_path)
    primary = summary.loc[summary.role.eq("primary")].set_index(
        ["parent_direction", "double_direction"], verify_integrity=True
    )
    overall = primary.loc[("all", "all")]
    directions = ("same", "opposite")
    double_groups = ("above", "below")
    joint = primary.loc[[(d, g) for d in directions for g in double_groups]]
    if joint.n_pair_programs.sum() != overall.n_pair_programs:
        raise ValueError("The four sign groups must cover every primary pair-program observation for this figure.")
    if (joint.n_pairs <= 0).any() or not np.isfinite(joint[["addition_mae", "calibrated_mae", "signed_miss"]]).all().all():
        raise ValueError("Every plotted stratum must contain finite measured errors.")
    checks = pd.read_csv(checks_path)
    crossed = checks.loc[
        checks.check.eq("crossed_cells") & checks.role.eq("primary") & checks["size"].eq("all")
        & checks.parent_direction.eq("opposite") & checks.double_direction.eq("above")
    ].set_index(["select_cells", "evaluate_cells"], verify_integrity=True)
    gains = (crossed.addition_mae - crossed.calibrated_mae).loc[[("A", "B"), ("B", "A")]]
    if not np.isfinite(gains).all():
        raise ValueError("The disjoint-cell check requires two finite cross-half gains.")

    colors = ["#788793", "#A24822"]
    style = {"font.family": "DejaVu Sans", "font.size": 9, "text.color": "#202B32",
             "svg.fonttype": "none", "svg.hashsalt": "norman-direction-errors"}
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 3, figsize=(9.4, 3.25), gridspec_kw={"width_ratios": [1, 1, 1.30]})
        fig.subplots_adjust(left=.085, right=.98, bottom=.24, top=.84, wspace=.47)
        for i, direction in enumerate(directions):
            ax = axes[i]
            group = joint.xs(direction).loc[list(double_groups)]
            for j, (key, label) in enumerate([("addition_mae", "Addition"), ("calibrated_mae", "Calibrated")]):
                bars = ax.bar(np.arange(2) + (j-.5)*.37, group[key], width=.33, color=colors[j], label=label)
                ax.bar_label(bars, fmt="%.3f", fontsize=8, padding=2)
            ax.set_xticks([0, 1], ["Above", "Below"])
            ax.set_ylim(0, .85)
            ax.set_title(["A   Same-direction singles", "B   Opposite-direction singles"][i],
                         loc="left", fontsize=10, weight="semibold", pad=12)
        fig.text(.344, .101, "Double vs. addition", ha="center")
        axes[0].set_ylabel("Mean absolute error")
        axes[1].tick_params(labelleft=False)
        gain_ax = axes[2]
        full = joint.loc[("opposite", "above")]
        values = [full.addition_mae-full.calibrated_mae, *gains]
        bars = gain_ax.bar(range(3), values, color=["#677B86", "#317E74", "#317E74"], width=.59)
        gain_ax.axhline(0, color="#76858B", lw=.8)
        gain_ax.bar_label(bars, fmt="%+.3f", fontsize=8, padding=3)
        gain_ax.set_xticks(range(3), ["Pooled", "A → B", "B → A"])
        gain_ax.set_ylim(min(values)-.045, max(values)+.048)
        gain_ax.set_title("C   Split-cell check", loc="left", fontsize=10, weight="semibold", pad=12)
        gain_ax.set_xlabel("Grouping → scoring cells")
        gain_ax.set_ylabel("MAE reduction")
        for ax in axes:
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#DBE1E0", linewidth=.55)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#98A3A6")
            ax.tick_params(length=3, color="#98A3A6")
        fig.legend(*axes[0].get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(.081, -.015),
                   frameon=False, ncols=2, fontsize=8.5)
        output_dir.mkdir(exist_ok=True, parents=True)
        fig.savefig(output_dir / "direction-errors.png", dpi=190, metadata={"Software": "CDSE"})
        fig.savefig(output_dir / "direction-errors.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=Path("results/program_errors/error-strata.csv"))
    parser.add_argument("--checks", type=Path, default=Path("results/program_errors/robustness/strata-checks.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/program_errors/figures"))
    options = parser.parse_args()
    plot_direction_errors(options.summary, options.output_dir, options.checks)
