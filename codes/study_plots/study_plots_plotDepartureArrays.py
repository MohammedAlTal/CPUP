import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle

from .departure_canvas import INK, MUTED, PURPLE, RULE, departure_canvas
from .departure_programs import PROGRAMS
from .departure_rho import departure_rho


def plot_departure_arrays(base):
    """Contrast within-orientation networks with crossed correlations and true diagonal agreement."""
    names = list(PROGRAMS.values())
    table = pd.read_csv(base/"profiles.csv").query("screen=='Wessels'")
    a,b = [table.loc[table["view"].eq(tag)].set_index("pair").sort_index() for tag in ("shared","measured")]
    pd.testing.assert_index_equal(a.index,b.index)
    x,y = a[names].to_numpy(), b[names].to_numpy()
    xy = departure_rho(x,y)
    combined = np.tril(departure_rho(x),-1)+np.triu(departure_rho(y),1)
    fig,ax = departure_canvas("Replication   /   Wessels   /   86 matched pairs",
        "Similar network shapes can hide poor agreement on individual pairs",
        "Each cell is a Spearman correlation across the same 86 knockdowns. The right matrix separates the RNA measurements used for its two endpoints.",PURPLE)
    short = ["Glycolysis","Ribosome","Translation","Complex I","III / IV","Proteasome","Splicing","Chaperones"]
    cmap = LinearSegmentedColormap.from_list("coresponse",["#B3431A","#F5C9A1","#FAFAF9","#8FD4CA","#00675E"])
    norm = Normalize(-.8,.8,clip=True)
    step=.598
    for k,(left,mat) in enumerate([(2.14,combined),(9.83,xy)]):
        ax.text(left-1.60,6.88,["A    Within each array","B    Between arrays"][k],weight="bold",size=14.2)
        ax.text(left-1.60,6.56,["Array 1 below the diagonal   /   Array 2 above","Array 1 on rows   /   Array 2 on columns"][k],color=MUTED,size=11.0)
        for i,txt in enumerate(short):
            yc=5.83-step*i
            ax.text(left-.12,yc,txt,ha="right",va="center",size=10.8)
            ax.text(left+step*(i+.5),6.23,str(i+1),va="center",ha="center",size=10.7,weight="bold",color=MUTED)
            ax.text(left-1.60,yc,str(i+1),ha="left",va="center",size=9.8,color=MUTED)
            for j,v in enumerate(mat[i]):
                xc = left+step*(j+.5)
                empty = not k and i==j
                ax.add_patch(Rectangle((xc-step*.49,yc-step*.49),step*.98,step*.98,
                             fc="#E8EDF1" if empty else cmap(norm(v)),ec=PURPLE if k and i==j else "white",
                             lw=1.7 if k and i==j else .5))
                text = f"{v:.3f}" if k and i==j else f"{v:.2f}".replace("-0.00","0.00")
                ax.text(xc,yc,"–" if empty else text,va="center",ha="center",
                        size=9.9,weight="bold" if k and i==j else "normal",color="white" if abs(v)>.58 else INK)
    ax.plot([.45,15.12],[1.13]*2,color=RULE,lw=1.2)
    ax.text(.48,.79,"Read the purple diagonal for repeatability of each program. Only splicing exceeds 0.30. No off-diagonal pair reaches ±0.30 in the same direction both ways.",size=10.65)
    ax.text(.48,.37,"Orange indicates negative correlations, white indicates zero and teal indicates positive correlations. The two arrays are technical readouts from the same screen.",color=MUTED,size=10.5)
    return fig
