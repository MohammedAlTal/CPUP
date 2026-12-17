"""Plot Norman forecast errors and the signed large responses shared across additive rules."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_scale_comparison(result_dir: Path, output_dir: Path) -> None:
    """Compare both additive rules within each RNA readout and show measured event agreement."""
    errors = pd.read_csv(result_dir / "scale-errors.csv").query("role == 'primary'")
    errors = errors.set_index(["support", "score_space"], verify_integrity=True)
    overlaps = pd.read_csv(result_dir / "event-overlap.csv").query("role == 'primary'")
    overlaps = overlaps.set_index(["comparison", "direction"], verify_integrity=True)
    scopes = [("common_log", "Common log₂"), ("native", "Native scales"), ("strict", "Both scales")]
    overall, feasible = errors.loc["all"], errors.loc["common_feasible"]
    if not (overall.n_pair_programs.nunique() == 1 and overall.n_pairs.nunique() == 1):
        raise ValueError("The two scoring readouts must cover the same primary observations.")
    for key in ["log", "cpm"]:
        if feasible.loc[key, "n_pair_programs"] > overall.loc[key, "n_pair_programs"]:
            raise ValueError("The boundary check must be a subset of the complete comparison.")

    style = {"font.family": "DejaVu Sans", "font.size": 9, "text.color": "#20333E",
             "svg.fonttype": "none", "svg.hashsalt": "norman-additive-scales"}
    with plt.rc_context(style):
        fig, (left, right) = plt.subplots(1, 2, figsize=(8.0, 3.45), gridspec_kw={"width_ratios": [1, 1.42]})
        fig.subplots_adjust(left=.092, right=.985, bottom=.29, top=.85, wspace=.33)
        for j, (column, label, color) in enumerate([("log_mae", "Log₂ addition", "#64547D"),
                                                    ("linear_mae", "Linear addition", "#B56331")]):
            values = overall.loc[["log", "cpm"], column]
            bars = left.bar(np.arange(2) + (j-.5)*.37, values, width=.34, color=color, label=label)
            left.bar_label(bars, fmt="%.3f", fontsize=8.2, padding=3)
        left.set_xticks([0, 1], ["Log₂ shift", "CPM shift"])
        left.set_ylim(0, .80)
        left.set_xlabel("RNA readout")
        left.set_ylabel("Mean absolute error")
        left.set_title("A   Prediction error", loc="left", size=11, weight="semibold", pad=11)
        for j, (direction, label, color) in enumerate([("above", "Above addition", "#15756D"),
                                                      ("below", "Below addition", "#507196")]):
            group = overlaps.xs(direction, level="direction").loc[[key for key, _ in scopes]]
            if (group.persistent > group.reference_large).any() or (group.reference_large <= 0).any():
                raise ValueError("Each persistence estimate needs a valid nonzero reference count.")
            bars = right.bar(np.arange(len(group)) + (j-.5)*.39, group.persistent / group.reference_large * 100,
                             width=.36, color=color, label=label)
            right.bar_label(bars, labels=[f"{int(k)}/{int(n)}" for k, n in zip(group.persistent, group.reference_large)],
                            fontsize=7.8, padding=3)
        right.set_xticks(range(len(scopes)), [name for _, name in scopes])
        right.set_ylim(0, 108)
        right.set_yticks([0, 25, 50, 75, 100])
        right.set_ylabel("Persistent events (%)")
        right.set_title("B   Departures from addition", loc="left", size=11, weight="semibold", pad=11)
        for ax in (left, right):
            ax.legend(ncols=2, loc="upper center", bbox_to_anchor=(.5, -.25), frameon=False, fontsize=8,
                      handlelength=1.25, columnspacing=1.1)
            ax.set_axisbelow(True)
            ax.grid(axis="y", lw=.55, color="#DFE3E2")
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#97A4A6")
            ax.tick_params(length=3, color="#97A4A6")
        output_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_dir / "addition-scales.png", dpi=190, metadata={"Software": "CDSE"})
        fig.savefig(output_dir / "addition-scales.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-dir", type=Path, default=Path("results/addition_scales"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/addition_scales/figures"))
    args = parser.parse_args()
    plot_scale_comparison(args.result_dir, args.output_dir)
