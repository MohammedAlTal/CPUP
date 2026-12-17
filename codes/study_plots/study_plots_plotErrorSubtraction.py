import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

from .departure_canvas import BLUE, INK, MUTED, PURPLE, RULE, TEAL, departure_canvas


def plot_error_subtraction(base):
    """Show how reusing the same subtracted singles changes apparent agreement in each program."""
    table = pd.read_csv(base/"subtraction.csv").set_index("program")
    fig,ax = departure_canvas("Wessels   /   THP-1 knockdown   /   86 pairs",
        "Reusing the same parent measurements inflates agreement",
        "For each program, compare the ranking of the same 86 perturbations in the two guide arrays. Only the source of the subtracted parent responses changes.",PURPLE)
    labels = ["Doubles","Parent sums","Reuse first","Reuse second","Reuse mean","Separate"]
    ramp = LinearSegmentedColormap.from_list("readout",["#F5F8FA","#C3E7E2","#389F98","#00564F"])
    xcoords = [3.36,5.22,7.38,9.24,11.10,13.27]
    for lo,hi,title,color in [(0,1,"Before subtraction",BLUE),(2,4,"Residuals with shared parents",PURPLE),(5,5,"Disjoint parents",TEAL)]:
        ax.plot([xcoords[lo],xcoords[hi]+1.81],[6.97]*2,lw=2.6,color=color)
        ax.text((xcoords[lo]+xcoords[hi]+1.81)/2,6.61,title,ha="center",size=11.9,color=color,weight="bold")
    ax.text(.47,6.15,"RNA program",size=12.2,weight="bold")
    for x,label in zip(xcoords,labels,strict=True):
        ax.text(x+.9,6.15,label,size=11.15,weight="bold",ha="center")
    for i,(name,r) in enumerate(table.iterrows()):
        y = 5.71-.458*i
        ax.text(.47,y,name,size=11.3,va="center")
        for x,v in zip(xcoords,r,strict=True):
            ax.add_patch(Rectangle((x,y-.214),1.81,.428,fc=ramp(v/.9),lw=0))
            ax.text(x+.905,y,f"{v:.3f}",ha="center",va="center",size=11.3,color="white" if v>.55 else INK)
    ax.text(.47,1.85,"Median ρ",weight="bold",va="center",size=12.6)
    for x,v in zip(xcoords,table.median(),strict=True):
        ax.text(x+.905,1.85,f"{v:.3f}",size=12.7,weight="bold",va="center",ha="center",color=INK)
    ax.plot([.44,15.06],[1.50]*2,lw=1,color=RULE)
    ax.text(.47,1.10,"A shared estimate enters both residuals with a minus sign. A noisy parent measurement can therefore make unrelated residuals look similar.",size=11.1)
    ax.text(.47,.70,"The rightmost column uses separate parent cells and separate double measurements. Only the spliceosome readout reaches 0.30.",size=10.9,color=MUTED)
    ax.text(.47,.33,"Cell groups are disjoint within this screen. They do not represent independent biological studies.",size=10.6,color=MUTED)
    return fig
