"""Compare repeatable above- and below-addition responses across the 32 frozen RNA programs."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

from .network_layout import network_layout


def plot_rank_comparison(comparison, norman_ranking, output_dir):
    """Plot each screen's fraction of pairs with repeated departures on the same symmetric percent axis."""
    table = pd.read_csv(comparison)
    reference = pd.read_csv(norman_ranking)[["program_id", "confirmed_above", "confirmed_below"]]
    reference = reference.rename(columns={"confirmed_above": "norman_above", "confirmed_below": "norman_below"})
    table = table.merge(reference, on="program_id", how="left", validate="one_to_one")
    table = table.rename(columns={"wessels_confirmed_above": "wessels_above",
                                  "wessels_confirmed_below": "wessels_below"})
    table = table.sort_values(["wessels_rank", "endpoint_label"], ignore_index=True,
                              key=lambda col: col.str.casefold() if col.name == "endpoint_label" else col)
    if len(table) != 32 or table.norman_above.isna().any() or not table.program_id.is_unique:
        raise ValueError("Every frozen primary program must appear exactly once.")
    short = table.endpoint_label.str.replace(r" (transcripts|subunits|machinery|markers|enzymes)$", "", regex=True)
    short = short.replace({"Condensin and cohesin": "Condensin / cohesin",
                           "Glutathione and redox defense": "Redox defense",
                           "Kinetochore and checkpoint": "Kinetochore / checkpoint",
                           "Cytosolic ribosomal protein": "Cytosolic ribosome",
                           "Replication origin licensing": "Origin licensing"})
    network_labels = network_layout().set_index("program_id").label.str.replace("\n", " ", regex=False)
    short = table.program_id.map(network_labels).fillna(short)
    if not short.is_unique:
        raise ValueError("Each program requires a distinct short label.")
    for screen in ("norman", "wessels"):
        counts = table[[f"{screen}_below", f"{screen}_above"]]
        tested = table[f"{screen}_eligible_pairs"]
        if (not tested.gt(0).all() or tested.nunique() != 1 or counts.isna().any().any()
                or counts.lt(0).any().any() or not counts.sum(axis=1).eq(table[f"{screen}_confirmed"]).all()
                or counts.sum(axis=1).gt(tested).any()):
            raise ValueError(f"Invalid signed counts or pair denominators for {screen}.")
        table[f"{screen}_left"] = -100 * counts.iloc[:, 0] / tested
        table[f"{screen}_right"] = 100 * counts.iloc[:, 1] / tested
    limit = table[[s+"_"+side for s in ("norman", "wessels") for side in ("left", "right")]].abs().max().max()
    limit = max(2, np.ceil(limit))
    colors = {"below": "#34708D", "above": "#B86633"}
    rc = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": "#24313A",
          "svg.fonttype": "none", "svg.hashsalt": "knockdown-program-ranking"}
    output_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(rc):
        fig, axes = plt.subplots(1, 2, figsize=(7.75, 7.85), sharey=True)
        fig.subplots_adjust(left=.31, right=.982, bottom=.108, top=.948, wspace=.14)
        y = np.arange(len(table))
        for ax, screen in zip(axes, ("norman", "wessels")):
            ax.barh(y, table[f"{screen}_left"], height=.59, color=colors["below"])
            ax.barh(y, table[f"{screen}_right"], height=.59, color=colors["above"])
            ax.axvline(0, color="#58676E", lw=.8, zorder=1)
            ax.grid(axis="x", color="#D6DADA", lw=.55)
            ax.set_axisbelow(True)
            ax.set_xlim(-limit*1.055, limit*1.055)
            # Show absolute prevalence on both sides of the no-departure center line.
            ax.set_xticks(np.linspace(-limit, limit, 5))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda tick, _: f"{abs(tick):g}"))
            ax.set_title(f"{screen.title()}  ·  {table[f'{screen}_eligible_pairs'].iat[0]} pairs",
                         fontsize=10, weight="semibold", pad=9)
            ax.spines[["top", "left", "right"]].set_visible(False)
            ax.spines["bottom"].set_color("#98A5A9")
            ax.tick_params(axis="x", labelsize=8, color="#839397", length=2)
            ax.tick_params(axis="y", labelsize=8.2, length=0, pad=6)
        axes[0].set_yticks(y, short)
        axes[0].set_ylim(len(table)-.44, -.66)
        handles = [Patch(facecolor=color, label=label) for color, label in
                   [(colors["below"], "Below addition"), (colors["above"], "Above addition")]]
        fig.text(.645, .054, "Eligible pairs (%)", ha="center", fontsize=8.5)
        fig.legend(handles=handles, frameon=False, loc="lower center", bbox_to_anchor=(.645, .006),
                   ncol=2, columnspacing=1.6, handlelength=1.2, fontsize=8.3)
        fig.savefig(output_dir / "norman-wessels-programs.png", dpi=200, metadata={"Software": "Matplotlib"})
        fig.savefig(output_dir / "norman-wessels-programs.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison", type=Path, default=Path("results/knockdown_replication/rank-comparison.csv"))
    parser.add_argument("--norman-ranking", type=Path, default=Path("results/program_repeatability/program-ranking.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/knockdown_replication/figures"))
    args = parser.parse_args()
    plot_rank_comparison(args.comparison, args.norman_ranking, args.output_dir)
