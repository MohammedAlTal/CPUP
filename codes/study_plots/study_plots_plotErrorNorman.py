import pandas as pd
from matplotlib.patches import Circle, Rectangle

from .departure_canvas import BLUE, INK, MUTED, ORANGE, PALE, RULE, TEAL, departure_canvas


def plot_error_norman(base):
    """Contrast the original associations and estimated repeatable component for all six Norman links."""
    original = pd.read_csv(base/"full-norman.csv")
    estimates = pd.read_csv(base/"edges.csv").query("setting=='norman'")
    pairs = original.merge(estimates,left_on=["panel_a","panel_b"],right_on=["program_a","program_b"],validate="1:1")
    names = {"g1s_replication":"G1/S","glycolytic_enzymes":"Glycolysis","mhci_loading":"MHC-I",
             "erythroid_output":"Erythroid"}
    coords = {"G1/S":(1.15,5.51),"Glycolysis":(3.34,3.70),"MHC-I":(5.53,5.51),"Erythroid":(3.34,1.76)}
    fig,ax = departure_canvas("Norman   /   K562 activation   /   104 development pairs",
        "The four previously stable links retain their direction",
        "The network shows parent-weighted estimates for the four links highlighted in the original cell-resampling analysis. The table includes every link.",BLUE)
    ax.text(.48,6.86,"Estimated repeatable component",size=13.9,weight="bold")
    ax.text(7.00,6.86,"Changes across measurement choices",size=13.9,weight="bold")
    ax.plot([6.50,6.50],[1.31,6.53],color=RULE,lw=1.1)
    ax.plot([.45,15.1],[6.55,6.55],color=RULE,lw=1.1)
    for x,label in [(10.47,"Full RNA"),(11.86,"Within"),(13.24,"Crossed"),(14.94,"Weighted")]:
        ax.text(x,6.13,label,weight="bold",size=11.1,ha="right",color=BLUE)
    ax.text(7.00,6.13,"Program pair",weight="bold",size=11.1,color=BLUE)
    for i,r in enumerate(pairs.itertuples()):
        a,b = names[r.panel_a],names[r.panel_b]
        if "Erythroid" not in (a,b) or "Glycolysis" in (a,b):
            (x,y),(u,v)=coords[a],coords[b]
            color = TEAL if r.adaptive>0 else ORANGE
            ax.plot([x,u],[y,v],color=color,lw=1.65+26*abs(r.adaptive),solid_capstyle="round")
            ax.text((x+u)/2,(y+v)/2,f"{r.adaptive:+.3f}",color=color,weight="bold",size=11.9,ha="center",va="center",
                    bbox=dict(facecolor="white",edgecolor="none",pad=1.65))
        h = 5.71-.548*i
        if i%2==0:
            ax.add_patch(Rectangle((6.89,h-.256),8.24,.512,fc=PALE,lw=0))
        ax.text(7.00,h,a+" / "+b,va="center",size=10.9)
        for x,value in [(10.47,r.rho),(11.86,r.within),(13.24,r.cross),(14.94,r.adaptive)]:
            ax.text(x,h,f"{value:+.3f}",va="center",ha="right",size=11.2,
                    color=TEAL if value>0 else ORANGE,weight="bold" if x>14 else "normal")
    for name,(x,y) in coords.items():
        ax.add_patch(Circle((x,y),.31,lw=2.4,ec="white",fc=BLUE,zorder=3))
        ax.text(x+.5 if x==3.34 else x,y if x==3.34 else y-.58,name,size=12.1,weight="bold",
                va="center",ha="left" if x==3.34 else "center")
    ax.text(7.00,2.29,"Full RNA uses every available cell. The three other columns",size=11.2,color=MUTED)
    ax.text(7.00,1.97,"average the same 50 four-way cell splits. Compare within",size=11.2,color=MUTED)
    ax.text(7.00,1.65,"those columns to separate estimator changes from cell depth.",size=11.2,color=MUTED)
    ax.plot([.45,15.1],[1.13]*2,color=RULE,lw=1.1)
    ax.text(.48,.77,"Teal links indicate positive co-response and orange links indicate negative co-response. Width follows absolute score. These links have no causal direction.",size=10.7)
    ax.text(.48,.36,"The weighted network had lower held-out error than ordinary correlations. Multiplying the entire network by one fitted factor lowered error further.",color=MUTED,size=10.8)
    return fig
