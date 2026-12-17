"""Compare held-out prediction error and recovery of large departures from addition."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_nonlinear_comparison(result_dir: Path, output_dir: Path) -> None:
    """Draw pair-weighted errors and directional event counts for the two fitted models."""
    models = ["calibrated", "nonlinear"]
    labels = ["Calibrated sum", "Sum + tree"]
    palette = ["#3B5984", "#A24925"]
    overall = pd.read_csv(result_dir / "overall-errors.csv").query("role == 'primary'").set_index("model").loc[models]
    folds = pd.read_csv(result_dir / "fold-errors.csv").query("role == 'primary'").pivot(
        index="development_fold", columns="model", values="mae"
    ).sort_index()
    diffs = folds["nonlinear"] - folds["calibrated"]
    contrasts = pd.read_csv(result_dir / "paired-contrasts.csv")
    contrast = contrasts.query("role == 'primary' and reference == 'calibrated' and candidate == 'nonlinear'").squeeze()
    events = pd.read_csv(result_dir / "signed-events.csv").query("role == 'primary'").set_index(
        ["direction", "model"], verify_integrity=True
    )
    n_pairs = int(overall.loc["calibrated", "n_pairs"])
    n_programs = int(overall.loc["calibrated", "n_programs"])
    if (len(folds) != 5 or not overall.n_pair_programs.eq(n_pairs * n_programs).all()
            or not np.isclose(overall.loc["nonlinear", "mae"] - overall.loc["calibrated", "mae"], contrast.delta_mae)):
        raise ValueError("Overall scores, folds and paired contrast must refer to the same primary comparison.")

    style = {"font.family": "DejaVu Sans", "font.size": 9, "text.color": "#20333E",
             "svg.fonttype": "none", "svg.hashsalt": "norman-nonlinear-comparison"}
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 3, figsize=(9.2, 3.2), gridspec_kw={"width_ratios": [1.4, 1, 1]})
        fig.subplots_adjust(left=.086, right=.98, bottom=.25, top=.85, wspace=.45)
        ax = axes[0]
        all_position = len(diffs) + .7
        ax.bar(np.arange(len(diffs)), diffs, color="#83919A", width=.67)
        ax.errorbar(all_position, contrast.delta_mae,
                    yerr=[[contrast.delta_mae-contrast.ci_low], [contrast.ci_high-contrast.delta_mae]],
                    fmt="D", markersize=5, capsize=4, color="#283B45")
        ax.axhline(0, color="#6D7B81", lw=.8)
        ax.set_xticks([*range(len(diffs)), all_position], [*map(str, diffs.index), "All"])
        ax.set_xlabel("Held-out fold")
        ax.set_ylabel("Tree − calibrated MAE")
        ax.set_title("A   Change in error", loc="left", size=11, weight="semibold", pad=11)
        for subplot, metric, heading in [(1, "recall", "B   Recall"), (2, "precision", "C   Precision")]:
            ax = axes[subplot]
            for j, (model, name, color) in enumerate(zip(models, labels, palette)):
                group = events.xs(model, level="model").loc[["above", "below"]]
                bars = ax.bar(np.arange(2) + (j-.5)*.37, 100*group[metric], width=.34, color=color, label=name)
                ax.bar_label(bars, fmt="%.1f", fontsize=8.2, padding=2)
            ax.set_xticks([0, 1], ["Above", "Below"])
            ax.set_ylabel("Percent")
            ax.set_ylim(0, 16 if metric == "recall" else 100)
            ax.set_title(heading, loc="left", size=11, weight="semibold", pad=11)
        for ax in axes:
            ax.set_axisbelow(True)
            ax.grid(axis="y", lw=.55, color="#DFE3E2")
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#97A4A6")
            ax.tick_params(length=3, color="#97A4A6")
        fig.text(.685, .103, "Double vs. addition", ha="center")
        fig.legend(*axes[1].get_legend_handles_labels(), loc="lower right", bbox_to_anchor=(.977, -.01),
                   ncols=2, frameon=False, fontsize=8.5)
        output_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_dir / "nonlinear-comparison.png", dpi=190, metadata={"Software": "CDSE"})
        fig.savefig(output_dir / "nonlinear-comparison.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-dir", type=Path, default=Path("results/program_nonlinear"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/program_nonlinear/figures"))
    args = parser.parse_args()
    plot_nonlinear_comparison(args.result_dir, args.output_dir)
