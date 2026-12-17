"""Plot the full Norman RNA-program ranking and the status of the nominated departures."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import pandas as pd

from .program_labels import PROGRAM_LABELS


def plot_program_ranking(result_dir: Path, output_dir: Path) -> None:
    """Show every nominated pair as a block and rank programs by the number repeating in both halves."""
    table = pd.read_csv(result_dir / "program-ranking.csv")
    table = table.sort_values("rank", kind="stable", ignore_index=True)
    confirmed = pd.read_csv(result_dir / "confirmed-responses.csv")
    counts = confirmed.groupby(["program_id", "direction"]).size().unstack(fill_value=0)
    counts = counts.reindex(index=table.program_id, columns=["above", "below"], fill_value=0)
    if (not table.program_id.is_unique or len(table) != 32 or table.candidates.sum() != 192
            or not table.eligible_pairs.eq(104).all() or not table.confirmed.le(table.candidates).all()
            or not table["rank"].eq(table.confirmed.rank(method="min", ascending=False)).all()
            or not (counts.above.to_numpy() == table.confirmed_above.to_numpy()).all()
            or not (counts.below.to_numpy() == table.confirmed_below.to_numpy()).all()
            or not table.confirmed.eq(table.confirmed_above + table.confirmed_below).all()):
        raise ValueError("The program ranks, denominator or signed counts differ from the event table.")
    colors = {"above": "#AD4A22", "below": "#226987", "other": "#DEDFDC"}
    style = {"font.family": "DejaVu Sans", "svg.fonttype": "none",
             "svg.hashsalt": "norman-program-repeatability", "text.color": "#202A2E",
             "axes.labelcolor": "#202A2E", "xtick.color": "#414D50", "ytick.color": "#202A2E"}
    with plt.rc_context(style):
        fig, ax = plt.subplots(figsize=(6.6, 7.8))
        fig.subplots_adjust(left=.29, right=.97, bottom=.075, top=.935)
        y = range(len(table))
        ax.barh(y, table.confirmed_above, color=colors["above"], height=.65, label="Above")
        ax.barh(y, table.confirmed_below, left=table.confirmed_above, color=colors["below"],
                height=.65, label="Below")
        ax.barh(y, table.candidates-table.confirmed, left=table.confirmed, color=colors["other"],
                height=.65, label="Other nominees")
        ax.set_yticks(y, table.program_id.map(PROGRAM_LABELS))
        ax.set_ylim(len(table)-.45, -.65)
        ax.set_xlim(0, int(table.candidates.max())+.25)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=10))
        ax.set_xlabel("Gene pairs (n = 104)", fontsize=10.8, labelpad=9)
        ax.grid(axis="x", color="#CFD3D2", lw=.55, alpha=.75)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#9BA5A3")
        ax.tick_params(axis="y", length=0, pad=7, labelsize=9.2)
        ax.tick_params(axis="x", length=3, width=.7, color="#919C9A", labelsize=9)
        fig.legend(*ax.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.59, .993),
                   ncol=3, frameon=False, fontsize=9, handlelength=1.25,
                   columnspacing=1.3, handletextpad=.45)
        output_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(output_dir / "program-ranking.png", dpi=200, metadata={"Software": "CDSE"})
        fig.savefig(output_dir / "program-ranking.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-dir", type=Path, default=Path("results/program_repeatability"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/program_repeatability/figures"))
    options = parser.parse_args()
    plot_program_ranking(options.result_dir, options.output_dir)
