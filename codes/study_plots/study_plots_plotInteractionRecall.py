import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.ticker import PercentFormatter

from .benchmark_evaluate import LABELS
from .response_figure_style import INK, MUTED


def plot_interaction_recall(root):
    """Show the published interaction retrieval task with the actual fraction recovered beside rank."""
    data = pd.read_csv(root / "results/published_benchmark/interaction-curves.csv")
    fig = Figure(figsize=(13.8,7.3))
    green, purple = "#007D6C", "#75448B"
    fig.text(.042,.91,"Even the leading method misses most nonadditive responses",fontsize=20.3,weight="bold")
    fig.text(.043,.848,"Norman   /   Published gene-level interaction retrieval   /   Five splits   /   5,035 labeled gene–pair responses among 124,000",
             fontsize=11.7,color=MUTED)
    ax = fig.add_axes([.081,.225,.423,.48])
    ax.set_title("A    Recall as more false discoveries are allowed",fontsize=13,loc="left",pad=19,weight="bold")
    colors = {"cdse_ridge":green, "no_change":purple}
    for method, group in data.groupby("method"):
        sel = group.loc[group.fdp.le(.50)]
        ax.plot(sel.fdp,sel.tpr,color=colors.get(method,"#B4C6D1"),lw=2.9 if method in colors else 1.5,
                zorder=3 if method in colors else 1)
    ax.set(xlim=(0,.50),ylim=(0,.30),xticks=np.arange(6)/10,yticks=np.arange(7)/20)
    ax.set_xlabel("False discovery proportion",fontsize=11.2,labelpad=7)
    ax.set_ylabel("Labeled responses recovered",fontsize=11.2,labelpad=6)
    ax.xaxis.set_major_formatter(PercentFormatter(1,0))
    ax.yaxis.set_major_formatter(PercentFormatter(1,0))
    ax.grid(axis="y",lw=.6,alpha=.24)
    for y,t,c in [(.265,"CDSE gene-wise ridge",green),(.236,"No change",purple),(.207,"Seven other references","#728D9F")]:
        ax.plot([.018,.044],[y,y],lw=3,color=c)
        ax.text(.055,y,t,va="center",fontsize=10.2,weight="bold",color=c)
    panel = fig.add_axes([.554,.19,.419,.545],xlim=(0,1),ylim=(0,1))
    panel.axis("off")
    panel.text(0,1.02,"B    Mean recall at selected thresholds",fontsize=13,weight="bold")
    panel.text(0,.916,"Ordered by recall at 20% false discoveries",fontsize=10.6,color=MUTED)
    order = data.query("fdp == 0.20").sort_values("rank").method
    for x,t in zip([0,.59,.783,.978],["Method","10%","20%","50%"]):
        panel.text(x,.827,t,ha="right" if x else "left",fontsize=10.7,color=MUTED,weight="bold")
    for i,method in enumerate(order):
        y = .747-i*.085
        if method in colors:
            panel.add_patch(Rectangle((-.01,y-.038),1.01,.076,fc="#DCF5EF" if method=="cdse_ridge" else "#F3ECF9"))
        panel.text(.01,y,LABELS[method],color=colors.get(method,INK),va="center",
                   weight="bold" if method in colors else "normal",fontsize=10.2)
        for x,f in zip([.59,.783,.978],[.10,.20,.50]):
            row = data.loc[data.method.eq(method) & data.fdp.eq(f)].iloc[0]
            panel.text(x,y,f"{row.tpr:.2%}",ha="right",va="center",fontsize=10.5,color=colors.get(method,INK),
                       weight="bold" if row["rank"]==1 else "normal")
    fig.text(.044,.084,"The labels flag unusually large deviations from addition for individual genes. Addition itself predicts zero deviations, so it has no curve.",
             fontsize=10.5,color=INK)
    fig.text(.044,.041,"Ahlmann-Eltze et al. (2025), Fig. 1c. The chart shows the 0–50% range. The table uses descriptive thresholds chosen after scoring.",
             fontsize=10.1,color=MUTED)
    return fig
