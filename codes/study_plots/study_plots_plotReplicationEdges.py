import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import INK, MUTED, PANEL_LABELS


def plot_replication_edges(root):
    """Compare the measured and forecast rank correlations on a common signed scale."""
    names = {**PANEL_LABELS, "g1s_replication": "G1/S", "mhci_loading": "MHC-I",
             "glycolytic_enzymes": "Glycolysis", "erythroid_output": "Erythroid",
             "myeloid_phagocyte_signature": "Phagocyte", "cytosolic_ribosomal_proteins": "Ribosomal"}
    models = ["addition", "own", "graph", "weighted", "uniform", "all"]
    labels = ["RNA", "Addition", "Own", "Strongest", "Votes", "Equal", "All four"]
    fig = Figure(figsize=(13.6, 8.7))
    ax = fig.add_axes([0,0,1,1],xlim=(0,13.6),ylim=(0,8.7))
    ax.axis("off")
    ax.text(.47,8.1,"Which program relationships survive prediction?",fontsize=21,weight="bold")
    ax.text(.49,7.68,"Spearman correlation across held-out pairs    /    Each row follows one relationship from measured RNA to six forecasts.",
            fontsize=11.5,color=MUTED)
    colors = LinearSegmentedColormap.from_list("signed",["#B74113","#FFEAD4","#FAFAF8","#C5EEE7","#00685C"])
    x = np.r_[4.36, 5.78 + 1.12*np.arange(6)]
    for j,label in enumerate(labels):
        ax.text(x[j],7.16,label,weight="bold",fontsize=11,ha="center")
    ax.text(.48,7.16,"Program pair",fontsize=11,weight="bold")
    for y, folder, title, accent in [(6.69,"graph_guided","Norman     /     K562 activation     /     104 pairs","#214D95"),
                                     (3.63,"wessels_replication","Wessels     /     THP-1 knockdown     /     136 pairs","#784270")]:
        table = pd.read_csv(root / "results" / folder / "relationships.csv")
        ax.text(.49,y,title,fontsize=11.8,weight="bold",color=accent)
        ax.plot([5.2,11.91],[y+.05]*2,color="#D9E4E9",lw=1.4)
        for k, ((a,b),group) in enumerate(table.groupby(["program_a","program_b"], sort=False)):
            row = y-.38-k*.363
            ax.text(.49,row,names[a]+"  ×  "+names[b],va="center",fontsize=11)
            estimates = group.set_index("model").predicted_rho.loc[models]
            for j,r in enumerate([group.observed_rho.iloc[0], *estimates]):
                ax.add_patch(Rectangle((x[j]-.547,row-.172),1.094,.344,fc=colors((r+1)/2)))
                ax.text(x[j],row,f"{r:+.2f}",weight="bold" if j==0 else "normal",
                        color="white" if abs(r)>.73 else INK,ha="center",va="center",fontsize=11)
        ax.text(.49,y-2.59,"Mean absolute gap from RNA ↓",color=accent,va="center",weight="bold",fontsize=10.6)
        for j,m in enumerate(models,1):
            ax.text(x[j],y-2.59,f"{table[table.model.eq(m)].absolute_gap.mean():.3f}",color=accent,
                    weight="bold",ha="center",va="center",fontsize=10.5)
    ax.imshow(np.linspace(1,0,250)[:,None],cmap=colors,aspect="auto",extent=(12.4,12.59,2.14,5.92))
    for y,lab in [(2.14,"−1"), (4.03,"0"), (5.92,"+1")]:
        ax.text(12.72,y,lab,color=MUTED,va="center",fontsize=11)
    ax.text(.48,.51,"Own uses one program. Strongest adds its most correlated neighbor. Votes and Equal average three neighbor forecasts. All four uses all programs.",
            fontsize=9.95,color=MUTED)
    ax.text(.48,.23,"G1/S and glycolysis use the same markers in both screens. The other two programs differ. Color shows association across perturbations.",
            fontsize=9.95,color=MUTED)
    return fig
