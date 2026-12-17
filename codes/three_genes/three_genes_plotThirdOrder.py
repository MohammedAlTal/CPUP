import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_third_order(table, output):
    """Plot the prespecified unfolded-protein-response contrasts and their disjoint cell halves."""
    data = pd.read_csv(table).query("program == 'unfolded_protein_response'").set_index(["markers", "treatment"])
    treatments = ["DMSO", "thapsigargin", "tunicamycin"]
    fig, axes = plt.subplots(1, 2, figsize=(8.3, 3.15), sharex=True, sharey=True)
    for ax, (key, label) in zip(axes, [("primary", "20 markers"), ("remove_direct_targets", "18 markers · targets removed")]):
        subset = data.loc[key].loc[treatments]
        y = np.arange(3)
        ax.axvline(0, color="#879092", lw=.9, ls="--", zorder=0)
        ax.hlines(y, subset.half_a_log2, subset.half_b_log2, color="#9aa7a7", lw=2, zorder=1)
        for col in ("half_a_log2", "half_b_log2"):
            ax.plot(subset[col], y, "o", markersize=4, mfc="white", mec="#677676", zorder=2)
        ax.plot(subset.third_order_log2, y, "D", color="#9c430e", ms=6, zorder=3)
        ax.set_yticks(y, ["Vehicle", "Thapsigargin", "Tunicamycin"])
        ax.set_xlim(-.16,.37)
        ax.set_xticks([-.1,0,.1,.2,.3])
        ax.set_ylim(-.55,2.55)
        ax.set_title(label, fontsize=10)
        ax.grid(axis="x", alpha=.2)
        ax.spines[["top","left","right"]].set_visible(False)
        ax.tick_params(length=0)
    fig.suptitle("Third-order RNA contrast in the unfolded protein response", fontsize=13, y=.98)
    fig.supxlabel("Third-order contrast (log₂ RNA units)", y=.09, fontsize=10)
    fig.text(.51,.018, "◆  All assigned cells     ○  Disjoint cell halves", ha="center", fontsize=8.4, color="#465050")
    fig.subplots_adjust(left=.14,right=.98,bottom=.26,top=.76,wspace=.13)
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=plot_third_order.__doc__)
    p.add_argument("--table",type=Path,default=Path("results/adamson_triple/third-order.csv"))
    p.add_argument("--output",type=Path,default=Path("results/adamson_triple/figures/upr-third-order.png"))
    args=p.parse_args()
    plot_third_order(args.table,args.output)
