from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle

from .response_figure_style import INK, MUTED, FAINT
from .retrieval_norman import retrieval_norman


def plot_retrieval_method(root: Path) -> Figure:
    """Trace the training partners of a held-out double using only its two measured single profiles."""
    d = retrieval_norman(root / "results/published_benchmark")
    idx = list(d["pairs"]).index("UBASH3B+PTPN12")
    if d["fit"][0,idx]:
        raise ValueError("The example must be held out.")
    a,b = d["parents"][idx]
    singles = d["singles"]
    unit = singles/np.maximum(np.linalg.norm(singles,axis=1,keepdims=True),1e-12)
    hist = d["parents"][d["fit"][0]]
    fig = Figure(figsize=(14.6, 8.3))
    ax = fig.add_axes([0,0,1,1], xlim=(0,14.6), ylim=(0,8.3))
    ax.set_axis_off()
    ax.text(.48, 7.77, "How a held-out pair borrows evidence from past doubles", size=22, weight="bold")
    ax.text(.49, 7.36, "Norman K562   /   Split 1   /   A line joins two targets measured together in training. Its width shows the weight given to that double.", size=11.8, color=MUTED)
    ax.plot([5.1,9.5],[4.28]*2, color="#BD5716", ls=(0,(3,3)), lw=2.0)
    ax.text(7.3, 4.63, "HELD OUT", ha="center", size=11, weight="bold", color="#AA4913")
    ax.text(7.3, 3.95, "Outcome hidden", ha="center", size=11, color=MUTED)
    for p,other,side,col,pale in [(a,b,-1,"#006F65","#DDF2EE"),(b,a,1,"#66509A","#EBE7FA")]:
        edges = [(d["targets"][k], np.exp(2*(np.clip(unit[other] @ unit[k],-1.,1.)-1)))
                 for pair in hist if p in pair for k in pair if k != p]
        edges.sort(key=lambda t:-t[1])
        x, cx = 7.3+side*4.8, 7.3+side*2.2
        tx = .49 if side == -1 else 14.11
        align = "left" if side == -1 else "right"
        ax.text(tx, 6.78, f"{len(edges)} training partners of {d['targets'][p]}", size=14, color=col, weight="bold", ha=align)
        ax.text(tx, 6.45, f"Weight by resemblance to {d['targets'][other]} alone", size=11.2, color=MUTED, ha=align)
        for (label,w), y in zip(edges,4.28+.565*(np.arange(len(edges))[::-1]-(len(edges)-1)/2),strict=True):
            ax.plot([cx,x],[4.28,y],lw=1+8*w,color=col,alpha=.72,solid_capstyle="round",zorder=1)
            ax.add_patch(Circle((x,y), .093,fc=pale,ec=col,lw=1.65,zorder=2))
            ax.text(x+side*.23, y, f"{w:.2f}", color=col, size=11.3, weight="bold", va="center", ha="right" if side<0 else "left")
            ax.text(tx, y, label, size=11.8, weight="bold", va="center", ha=align)
        ax.add_patch(Circle((cx,4.28), .69, fc=pale, ec=col, lw=2.8, zorder=3))
        ax.text(cx, 4.28, d["targets"][p], ha="center", va="center", size=13.2, weight="bold", color=col, zorder=4)
    ax.plot([.48,14.12],[2.20]*2,lw=1.1,color=FAINT)
    for x,title,t1,t2 in [(.48,"1   Compare singles","Measure cosine similarity across 1,000 genes.","More similar partners get larger weights."),
                          (5.17,"2   Pool past departures","For each gene, combine weighted departures","from addition with a training-wide average."),
                          (9.92,"3   Rank both directions","Score shifts above and below addition.","Sum both scores to rank each response.")]:
        ax.text(x,1.81,title,size=13.1,weight="bold",color=INK)
        ax.text(x,1.43,t1,size=10.4,color=MUTED)
        ax.text(x,1.16,t2,size=10.4,color=MUTED)
    ax.add_patch(Rectangle((.39,.25),13.82,.55,fc="#F0F5F7",lw=0))
    ax.text(.55,.525,"Each weight is exp[2 × (cosine − 1)]. A partner can occur on both sides. The lines describe training data and carry no causal direction.",size=11.1,va="center")
    return fig
