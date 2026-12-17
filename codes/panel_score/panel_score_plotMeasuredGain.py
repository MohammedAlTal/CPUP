from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


def plot_measured_gain(overall, breakdown, output):
    """Plot held-out gain from the central assay for each hidden group, with gene-pair bootstrap intervals."""
    primary_seed = {"norman": 4480, "wessels": 4500}
    groups = ["All hidden programs", "Cell cycle and DNA repair", "Respiration and mitochondria",
              "Metabolism", "RNA and translation", "Stress response", "Degradation"]
    colors = {"ridge": "#146478", "ensemble": "#B34432"}
    y = np.array([0., 1.27, 2.27, 3.27, 4.27, 5.27, 6.27])
    figdir = Path(output)
    figdir.mkdir(exist_ok=True, parents=True)
    style = {"font.family": "DejaVu Sans", "font.size": 9.5, "text.color": "#203134",
             "axes.labelcolor": "#203134", "xtick.color": "#344347", "svg.fonttype": "none",
             "svg.hashsalt": "cross-panel-heldout-mae"}
    handles = []
    with plt.rc_context(style):
        fig, axes = plt.subplots(1, 2, sharey=True, figsize=(9.7, 5.5))
        fig.subplots_adjust(left=.267, right=.977, top=.90, bottom=.21, wspace=.16)
        grouped = breakdown.loc[breakdown.level.eq("group")]
        lo, hi = min(0., grouped.ci_low.min()), max(0., grouped.ci_high.max())
        pad = .09*max(hi-lo, .001)
        for ax, dataset in zip(axes, primary_seed):
            select = overall.query("scenario == 'mixed' and dataset == @dataset")
            whole = select.loc[select.seed.eq(primary_seed[dataset])].assign(name=groups[0])
            details = breakdown.loc[breakdown.dataset.eq(dataset) & breakdown.level.eq("group")]
            frame = pd.concat([whole, details], ignore_index=True)
            frame = frame.set_index(["model", "name"], verify_integrity=True)
            counts = frame.loc["ensemble", "n_programs"].reindex(groups)
            if counts.isna().any() or counts.iloc[1:].sum() != counts.iloc[0]:
                raise ValueError("All eligible hidden RNA programs must have exactly one plotted group.")
            ax.set_xlim(lo-pad, hi+pad)
            ax.grid(axis="x", color="#E5E7E5", linewidth=.55, zorder=0)
            ax.axvline(0, color="#586265", linewidth=.85, zorder=1)
            ax.axhline(.64, color="#CBD3D3", linewidth=.85, zorder=0)
            for model, offset in [("ridge", -.18), ("ensemble", .18)]:
                part = frame.loc[model].reindex(groups)
                gain = part.absolute_gain.to_numpy()
                ax.barh(y + offset, gain, height=.275, color=colors[model], zorder=2)
                errors = np.vstack([gain - part.ci_low.to_numpy(), part.ci_high.to_numpy() - gain])
                ax.errorbar(gain, y + offset, xerr=errors, fmt="none", ecolor="#263337",
                            elinewidth=.95, capsize=2.0, capthick=.8, zorder=3)
            ax.set_title(f"{dataset.title()} · {int(whole.n_pairs.iloc[0])} pairs",
                         fontsize=12.3, weight="bold", loc="left", pad=8)
            ax.set_ylim(y[-1]+.50, -.65)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
            ax.tick_params(axis="y", length=0)
            ax.tick_params(axis="x", length=3, color="#8D9595", labelsize=8.8)
            ax.spines[["top", "left", "right"]].set_visible(False)
            ax.spines["bottom"].set_color("#929C9E")
            if dataset == "norman":
                ax.set_yticks(y, labels=[f"{label} ({int(n)})" for label, n in zip(groups, counts)])
                ax.get_yticklabels()[0].set_weight("bold")
        fig.text(.62, .115, "Error reduction from measuring the central panel (standardized MAE)",
                 ha="center", fontsize=10)
        for model, label in [("ridge", "Ridge"), ("ensemble", "Penalized ensemble")]:
            handles.append(Patch(facecolor=colors[model], label=label))
        fig.legend(handles=handles, ncol=2, loc="lower center", bbox_to_anchor=(.625, .012), frameon=False)
        fig.savefig(figdir / "measured-panel-gain.png", dpi=300, facecolor="white")
        fig.savefig(figdir / "measured-panel-gain.svg", metadata={"Date": None})
        plt.close(fig)
