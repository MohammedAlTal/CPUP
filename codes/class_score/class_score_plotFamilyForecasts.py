from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

NAMES = {"A_manual": "Manual", "B_hallmark": "Hallmark", "C_collectri": "CollecTRI",
         "D_nmf": "Control NMF", "E_coresponse": "Co-response"}


def plot_family_forecasts(summary, output: Path, evaluation="development"):
    """Show common-outcome gains over addition and over the same model using the anchor alone."""
    frame = summary.loc[summary.evaluation.eq(evaluation) & summary.task.eq("common")]
    datasets = sorted(frame.dataset.unique())
    if not datasets:
        raise ValueError(f"No common-outcome results for {evaluation}.")
    families = list(NAMES)
    labels = [NAMES[f] for f in families]
    colors = {"ridge": "#355A82", "ensemble": "#BE4C29"}
    markers = {"ridge": "s", "ensemble": "o"}
    offsets = {"ridge": -.14, "ensemble": .14}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.2, "svg.fonttype": "none",
                         "svg.hashsalt": "family-forecasts", "axes.unicode_minus": True})
    n = len(datasets)
    fig, axes = plt.subplots(n, 2, squeeze=False, figsize=(8.3, 1.25 + n * 2.25),
                             gridspec_kw={"width_ratios": [1.12, 1]})
    fig.subplots_adjust(left=.17, right=.965, top=.853 if n == 1 else .903,
                        bottom=.263 if n == 1 else .16, wspace=.2, hspace=.6)
    for i, dataset in enumerate(datasets):
        block = frame.loc[frame.dataset.eq(dataset)].set_index("family").reindex(families)
        if block.ensemble_mae.isna().any():
            raise ValueError("Each panel requires five comparable family estimates.")
        cohort = {"norman": "Norman", "wessels": "Wessels"}[dataset]
        participants = int(block.n_pairs.iloc[0])
        for j, reference in enumerate(["addition", "anchor_only"]):
            ax = axes[i, j]
            ax.set_axisbelow(True)
            ax.yaxis.grid(color="#E7E9E9", lw=.7)
            for y, model in enumerate(["ridge", "ensemble"]):
                name = model + "_gain_over_" + reference
                gain = block[name].to_numpy()
                low = block[name + "_lo"].to_numpy()
                high = block[name + "_hi"].to_numpy()
                ax.hlines(np.arange(5) + offsets[model], low, high, color=colors[model], lw=1.1)
                ax.scatter(gain, np.arange(5) + offsets[model], color=colors[model], s=26,
                           marker=markers[model], edgecolor="white", linewidth=.35, zorder=3)
            ax.axvline(0, color="#67737B", lw=.8)
            if j == 0:
                calibrated = float(block.calibrated_sum_gain_over_addition.iloc[0])
                ax.axvline(calibrated, color="#6C726F", lw=1.2, ls=(0, (3, 2)))
            ax.xaxis.set_major_locator(MaxNLocator(5, min_n_ticks=3))
            ax.ticklabel_format(axis="x", style="plain", useOffset=False)
            ax.set_yticks(np.arange(5), labels=labels if j == 0 else [])
            ax.tick_params(axis="y", length=0, pad=9)
            ax.tick_params(axis="x", length=3, color="#8A9399")
            ax.set_ylim(4.55, -.55)
            ax.spines[["top", "left", "right"]].set_visible(False)
            ax.spines["bottom"].set_color("#A6ADAF")
            if i == 0:
                ax.set_title(["Gain over addition", "Gain from adding family features"][j],
                             fontsize=11, fontweight="semibold", loc="left", pad=20)
            if j == 0:
                group = "historical pairs" if evaluation == "historical" else "development pairs"
                ax.text(0, 1.028, f"{cohort}  ·  {participants} {group}", transform=ax.transAxes,
                        va="bottom", fontsize=8.8, color="#404B51", fontweight="semibold")
    legend = [Line2D([], [], marker=markers[m], linestyle="none", markersize=6,
                     markerfacecolor=colors[m], markeredgewidth=0, label=title)
              for m, title in [("ridge", "Ridge"), ("ensemble", "Penalized ensemble")]]
    legend.append(Line2D([], [], color="#6C726F", ls="--", lw=1.2, label="Calibrated sum (left)"))
    fig.text(.57, .137 if n == 1 else .085, "Reduction in standardized mean absolute error",
             ha="center", color="#394348")
    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(.55, .014), ncol=3, frameon=False,
               columnspacing=1.8, handlelength=1.5, handletextpad=.4)
    output.mkdir(parents=True, exist_ok=True)
    for suffix in ["png", "svg"]:
        path = output / f"common-family-{evaluation}.{suffix}"
        fig.savefig(path, dpi=260, metadata={"Date": None} if suffix == "svg" else {})
    plt.close(fig)
