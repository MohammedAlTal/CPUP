import pandas as pd
from matplotlib.patches import Rectangle

from .departure_canvas import BLUE, INK, MUTED, PALE, PURPLE, RULE, TEAL, departure_canvas


def plot_departure_evidence(base):
    """Separate the recovered event counts from network forecast error and node accuracy."""
    scores = pd.read_csv(base/"models.csv").query("reference=='measured'")
    events = pd.read_csv(base/"nodes.csv").query("method=='partner' and reference=='measured'")
    fig,ax = departure_canvas("Evidence   /   177 matched genes   /   Eight programs",
        "Few large departures recur in multiple programs in THP-1",
        "A recovered event is a measured positive in the top 4% of signed-score magnitudes with the correct direction. Each screen uses its own label definition.")
    ax.text(.48,6.86,"A    Recovered genes under each pair, summed by program",size=13.3,weight="bold")
    ax.text(8.73,6.86,"B    Forecast accuracy over all 28 links",size=13.3,weight="bold")
    ax.plot([8.35,8.35],[1.35,7.02],color=RULE,lw=1)
    ax.text(.48,6.35,"Program",weight="bold",size=11.4)
    ax.text(.48,6.04,"Marker counts in brackets",size=10.3,color=MUTED)
    methods = {"partner":"Partner weighting","singles_tail":"Both singles","ridge":"Gene-wise ridge","no_change":"No change"}
    for i,(screen,col) in enumerate([("Norman",BLUE),("Wessels",PURPLE)]):
        x = 3.23+i*2.42
        ax.text(x,6.35,screen,size=12.4,weight="bold",color=col)
        ax.text(x,6.04,"Recovered / positive",size=10.4,color=MUTED)
        df = events[events.screen.eq(screen)]
        for j,r in enumerate(df.itertuples()):
            y=5.57-.455*j
            if i==0:
                ax.text(.48,y,f"{r.program}  [{r.markers}]",va="center",size=10.8)
            if r.positive:
                ax.add_patch(Rectangle((x,y-.082),1.18,.164,fc="#DDE5EA",lw=0))
                ax.add_patch(Rectangle((x,y-.082),1.18*r.recovered/r.positive,.164,fc=col,lw=0))
            else:
                ax.plot([x,x+1.18],[y,y],color=RULE,ls=":",lw=1.8)
            ax.text(x+2.14,y,f"{r.recovered:.0f} / {r.positive:.0f}" if r.positive else "—",ha="right",va="center",size=10.8,color=INK)
        ax.text(x,1.76,f"{df.recovered.sum():.0f} / {df.positive.sum():.0f}",weight="bold",size=13.4,color=col)
        right = scores[scores.screen.eq(screen)].set_index("method")
        y0 = 6.32-2.58*i
        ax.text(8.74,y0,screen+"   /   "+("122 pairs" if i==0 else "86 pairs, array 2"),weight="bold",color=col,size=11.3)
        ax.text(13.14,y0,"Edge error ↓",ha="right",size=10.7,weight="bold")
        ax.text(15.08,y0,"Node ρ ↑",ha="right",size=10.7,weight="bold")
        for j,(key,txt) in enumerate(methods.items()):
            row = right.loc[key]
            y=y0-.49-.43*j
            ax.text(8.74,y,txt,va="center",size=11)
            for q,(v,best) in enumerate([(row.edge_mae,row.edge_mae==right.edge_mae.min()),
                                          (row.median_node_rho,row.median_node_rho==right.median_node_rho.max())]):
                x1 = 13.14+1.94*q
                if best:
                    ax.add_patch(Rectangle((x1-1.21,y-.165),1.34,.33,fc="#DBF1EB",lw=0))
                ax.text(x1,y,f"{v:.3f}",ha="right",va="center",weight="bold" if best else "normal",
                        color=TEAL if best else INK,size=11.5)
    ax.text(.48,1.76,"All eight programs",size=11.4,weight="bold")
    ax.plot([.48,7.98],[2.11]*2,lw=1,color=RULE)
    ax.plot([.46,15.12],[1.24]*2,lw=1,color=RULE)
    ax.text(.48,.84,"Bars show the fraction of positives recovered. A dash means no labeled events. Joint recovery in two or more programs occurred in 25 Norman pairs and zero Wessels pairs.",size=10.35)
    ax.text(.48,.40,"Edge error is mean absolute correlation error. Node ρ is median predicted–measured rank agreement across programs. Green shading identifies the best result in each column.",size=10.3,color=MUTED)
    return fig
