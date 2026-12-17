import numpy as np
import pandas as pd
from matplotlib.patches import Circle

from .departure_canvas import INK, MUTED, ORANGE, RULE, TEAL, departure_canvas


def plot_departure_anchor(base):
    """Show the original four measured programs and the technical resampling range for every link."""
    table = pd.read_csv(base/"original-programs.csv")
    fig,ax = departure_canvas("Original programs   /   Norman K562   /   104 development pairs",
        "Four of six measured links keep their sign across cell resamples",
        "Each program is the measured double response minus its two single responses. The original marker data are separate from the 1,000-gene prediction study.")
    keys = ["g1s_replication","mhci_loading","glycolytic_enzymes","erythroid_output"]
    positions = dict(zip(keys,[(1.37,5.72),(5.63,5.72),(3.5,3.55),(3.50,1.72)],strict=True))
    names = dict(zip(keys,["G1/S","MHC-I","Glycolysis","Erythroid"],strict=True))
    ax.text(.47,6.85,"Measured co-response",size=14.4,weight="bold")
    ax.text(7.22,6.85,"All six links",size=14.4,weight="bold")
    ax.text(14.98,6.85,"Middle 95% of 300 cell resamples",size=11,color=MUTED,ha="right")
    for h in (6.55,1.14):
        ax.plot([.48,15.10],[h,h],color=RULE,lw=1)
    ax.plot([6.65,6.65],[1.4,6.31],color=RULE,lw=1)
    zero = 12.17
    for v in (-.6,-.3,0,.3,.6):
        xpos = zero+3.77*v
        ax.plot([xpos,xpos],[1.90,6.29],color=MUTED if not v else RULE,lw=1,ls="-" if not v else (0,(2,3)))
        ax.text(xpos,1.58,f"{v:+.1f}" if v else "0",ha="center",size=10.3,color=MUTED)
    for i,row in enumerate(table.sort_values("rho",ascending=False).itertuples()):
        color = TEAL if row.rho>0 else ORANGE
        stable = row.cell_low*row.cell_high>0
        a,b = row.panel_a,row.panel_b
        if stable:
            (x1,y1),(x2,y2) = positions[a],positions[b]
            ax.plot([x1,x2],[y1,y2],color=color,lw=2+10*abs(row.rho),solid_capstyle="round")
            ax.text((x1+x2)/2,(y1+y2)/2,f"{row.rho:+.2f}",ha="center",va="center",color=color,
                    size=12.6,weight="bold",bbox=dict(facecolor="white",edgecolor="none",pad=1.7))
        y = 5.95-i*.74
        ax.text(7.22,y,names[a]+" / "+names[b],va="center",size=11.2,weight="bold" if stable else "normal")
        ax.plot([zero+3.77*row.cell_low,zero+3.77*row.cell_high],[y,y],color=color if stable else "#93A5AE",lw=6.1,solid_capstyle="round")
        x = zero+3.77*row.rho
        ax.plot([x,x],[y-.13,y+.13],lw=2.7,color=INK)
        ax.text(15.04,y,f"{row.rho:+.2f}",ha="right",va="center",size=11.2,weight="bold",color=color)
    for j,(key,(x,y)) in enumerate(positions.items()):
        ax.add_patch(Circle((x,y),.32,ec="white",fc=["#316A9A","#975081","#B75C12","#0B776C"][j],lw=2.2,zorder=4))
        ax.text(x+(.50 if j>=2 else 0),y+(.01 if j>=2 else -.65),names[key],ha="left" if j>=2 else "center",
                va="center",size=12.3,weight="bold")
    ax.text(.48,.77,"Teal links are positive and orange links are negative. Line width follows |ρ|. Only links whose resampling range excludes zero appear on the left.",size=10.9)
    ax.text(.48,.37,"Black ticks mark the original Spearman ρ. The ranges describe cell sampling at fixed perturbations. They cannot establish causality or independent replication.",size=10.45,color=MUTED)
    return fig
