"""Illustrate all fixed-assay gains on the same hidden RNA outcomes."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

from .panel_labels import ASSAYS, GROUPS, SCREENS


def plot_rotation_heatmap(scores_path, output_dir):
    """Draw held-out ensemble gains in two identically scaled seven-assay by six-group matrices."""
    src = pd.read_csv(scores_path)
    src = src.loc[src.model.eq("ensemble") & src.endpoint_group.isin(GROUPS)]
    if len(src) != 84 or src.duplicated(["dataset", "assay", "endpoint_group"]).any():
        raise ValueError("Expected one ensemble estimate per assay and hidden group in both screens.")
    if not np.isfinite(src.percent_gain).all():
        raise ValueError("The gain matrix contains a missing or infinite result.")
    diverge = LinearSegmentedColormap.from_list("red_white_sea", ["#992925","#E9B6A4","#FBFAF6","#82B7B5","#095E65"])
    lower, upper = src.percent_gain.min(), src.percent_gain.max()
    lim = max(1., np.ceil(max(abs(lower), abs(upper))))
    norm = Normalize(-lim, lim)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    style = {"text.color":"#203134", "xtick.color":"#203134", "ytick.color":"#203134",
             "font.family":"DejaVu Sans","svg.fonttype":"none","svg.hashsalt":"watson-panel-rotation-matrix"}
    with plt.rc_context(style):
        fig, axes = plt.subplots(1,2,figsize=(13.5,5.6),sharey=True)
        fig.subplots_adjust(left=.213, right=.985, top=.733, bottom=.165, wspace=.13)
        fig.text(.213,.952,"Gain from measuring each panel",fontsize=16,weight="bold",va="center")
        fig.text(.213,.899,"Reduction in held-out ensemble error (%)",fontsize=10.5,va="center",color="#455C5C")
        fig.text(.202,.755,"Measured panel",fontsize=9.1,fontweight="semibold",ha="right")
        for ax, (dataset, (title, _, count)) in zip(axes, SCREENS.items()):
            block = src.loc[src.dataset.eq(dataset)]
            matrix = block.pivot(index="assay",columns="endpoint_group",values="percent_gain").loc[list(ASSAYS),list(GROUPS)]
            ranks = block.pivot(index="assay", columns="endpoint_group", values="measured_mae").loc[matrix.index,matrix.columns]
            if not np.isfinite(matrix.to_numpy()).all():
                raise ValueError("Missing measured assay or hidden group.")
            ax.imshow(matrix, cmap=diverge, norm=norm, interpolation="nearest", aspect="auto")
            ax.set_title(f"{title} · {count} pairs",loc="left",pad=26,fontsize=11.5,fontweight="semibold")
            ax.set_xticks(range(len(GROUPS)), labels=[v[0] for v in GROUPS.values()],fontsize=9.2)
            ax.xaxis.tick_top()
            ax.set_yticks(range(len(ASSAYS)),labels=[r[0] for r in ASSAYS.values()],fontsize=10)
            ax.tick_params(axis="both",which="both",length=0,pad=4)
            ax.set_xticks(np.arange(-.5,len(GROUPS)),minor=True)
            ax.set_yticks(np.arange(-.5,len(ASSAYS)),minor=True)
            ax.grid(which="minor",color="white",linewidth=1.35)
            ax.spines[:].set_visible(False)
            for i, values in enumerate(matrix.to_numpy()):
                for j, gain in enumerate(values):
                    value = "0.0" if abs(gain) < .05 else f"{gain:+.1f}".replace("-", "−")
                    rgb = diverge(norm(gain))[:3]
                    luminance = np.dot([.213,.715,.072], rgb)
                    ax.text(j,i,value,va="center",ha="center",fontsize=10.0,
                            color="white" if luminance < .50 else "#172A2B")
            for j, idx in enumerate(ranks.to_numpy().argmin(axis=0)):
                ax.add_patch(Rectangle((j-.458,idx-.447),.916,.894,facecolor="none",edgecolor="#192F30",linewidth=1.25))
        swatch = fig.add_axes([.213,.066,.175,.020])
        bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=diverge),cax=swatch,orientation="horizontal")
        bar.outline.set_visible(False)
        bar.set_ticks(np.linspace(-lim, lim, 5))
        bar.ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}".replace("-", "−")))
        bar.ax.tick_params(length=2,width=.5,labelsize=7.3,pad=1.4)
        fig.text(.396,.076,"Gain (%)",fontsize=8.4,va="center")
        fig.add_artist(Rectangle((.652,.063),.014,.022,transform=fig.transFigure,edgecolor="#192F30",
                                 facecolor="none",linewidth=1.15))
        fig.text(.672,.075,"Lowest error for that group",fontsize=8.4,va="center")
        fig.savefig(out/"panel-group-heatmap.png",dpi=270,facecolor="white")
        fig.savefig(out/"panel-group-heatmap.svg",metadata={"Date":None})
        plt.close(fig)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores",type=Path,default=Path("results/rotation_review/assay-group-gains.csv"))
    parser.add_argument("--output-dir",type=Path,default=Path("results/rotation_review/figures"))
    args=parser.parse_args()
    plot_rotation_heatmap(args.scores,args.output_dir)
