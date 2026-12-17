import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import INK, MUTED


def plot_sherlock_replay(root):
    """Separate the laboratory's reported pooled scores from within-pair checks on local predictions."""
    path = root / "results/sherlock_comparison"
    scores = pd.read_csv(path / "scores.csv").set_index("method").pooled_pearson
    runs = pd.read_csv(path / "reported-runs.csv").query("source == 'manuscript'").pooled_pearson
    diag = pd.read_csv(path / "pair-diagnostics.csv").pivot(index="combination",columns="method",
                                                           values="within_pair_pearson")
    delta = (diag.cdse_ridge-diag.additive_model).sort_values(ascending=False)
    if len(delta)!=22 or len(runs)!=5 or not np.isclose(scores.sherlock,runs.mean()):
        raise ValueError("Unexpected SHERLOCK comparison inputs.")
    fig = Figure(figsize=(14.2,8.1))
    ax = fig.add_axes([0,0,1,1],xlim=(0,14.2),ylim=(0,8.1))
    ax.axis("off")
    green, orange, violet = "#007C6C","#B34B16","#75418B"
    ax.text(.48,7.51,"The Azizi lab’s held-out combination task",fontsize=22.5,weight="bold")
    ax.text(.5,7.09,"Norman   /   109 training pairs and 105 singles   /   22 held-out pairs   /   3,270 genes   /   One shared split",fontsize=12,color=MUTED)
    ax.plot([.5,13.7],[6.81]*2,color="#CBDAE2")
    ax.plot([6.06]*2,[1.03,6.51],color="#CBDAE2")
    ax.text(.5,6.34,"A    Pooled Pearson correlation",fontsize=15,weight="bold")
    ax.text(.5,5.98,"All 71,940 gene–pair values enter one correlation.",fontsize=10.6,color=MUTED)
    for i,(m,title,note,c) in enumerate([
        ("cdse_ridge","Gene-wise ridge","Local fit with a fixed penalty",green),
        ("additive_model","Addition","Sum of the two measured single effects","#315E9D"),
        ("sherlock","SHERLOCK","Mean of five runs in the lab’s analysis notebook",violet)]):
        y = 5.21-i*1.18
        ax.add_patch(Rectangle((.5,y-.43),5.18,.88,fc=c,alpha=.08))
        ax.text(.67,y+.06,title,fontsize=13,color=c,weight="bold")
        ax.text(5.48,y+.04,f"{scores[m]:.4f}",fontsize=16,color=c,weight="bold",ha="right")
        ax.text(.67,y-.24,note,fontsize=10.1,color=MUTED)
    ax.text(.51,1.94,f"Reported SHERLOCK range    {runs.min():.4f} to {runs.max():.4f}",fontsize=11.3,color=violet,weight="bold")
    ax.text(.51,1.53,"We used the lab’s saved summary scores. Without its",fontsize=10.5)
    ax.text(.51,1.25,"per-pair predictions we cannot make a paired comparison.",fontsize=10.5)
    ax.text(6.43,6.34,"B    Where did ridge improve on addition?",fontsize=15,weight="bold")
    ax.text(6.43,5.98,f"Within-pair correlation rose for {(delta>0).sum()} of 22 pairs. Each row gives the change in r.",
            fontsize=10.6,color=MUTED)
    for col in range(2):
        start = 6.44+3.81*col
        ax.text(start,5.49,"Held-out pair",weight="bold",color=MUTED,fontsize=9.8)
        ax.text(start+3.31,5.49,"Δr",ha="right",weight="bold",color=MUTED,fontsize=10)
        zero=start+2.02
        ax.plot([zero,zero],[1.16,5.28],color="#C7D4DA",lw=1)
        for j,(pair,val) in enumerate(delta.iloc[11*col:11*(col+1)].items()):
            y = 5.08-.372*j
            c = green if val>0 else orange
            ax.text(start,y,pair,va="center",fontsize=9.55)
            ax.add_patch(Rectangle((zero,y-.071),val*10.4,.142,fc=c))
            ax.text(start+3.31,y,f"{val:+.3f}",ha="right",va="center",fontsize=10.1,color=c,weight="bold")
    ax.text(.5,.69,"These results describe a replay of the lab’s protocol on familiar data. The gene filter uses all cells, following the source notebooks.",
            fontsize=10.7,weight="bold")
    ax.text(.5,.33,"Zhang et al., SHERLOCK reproducibility notebook, Norman analysis. The lab model was not retrained here. Panel B compares only local forecasts.",
            color=MUTED,fontsize=10.3)
    return fig
