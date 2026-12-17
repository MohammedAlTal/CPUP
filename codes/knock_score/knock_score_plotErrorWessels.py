import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.patches import Rectangle

from .departure_canvas import BLUE, INK, MUTED, PALE, PURPLE, RULE, TEAL, departure_canvas
from .departure_programs import PROGRAMS


def plot_error_wessels(base):
    """Track all eight programs through within-view, crossed and parent-weighted estimates."""
    df = pd.read_csv(base/"full-wessels.csv")
    names = list(PROGRAMS.values())
    labels = ["Glycolysis","Ribosomal proteins","Translation factors","Complex I","Complexes III / IV",
              "Proteasome","Spliceosome","Chaperones"]
    fig,ax = departure_canvas("Wessels   /   Full array measurements   /   All 28 links",
        "Strong within-array links weaken when the measurements are separated",
        "Each link compares departures from addition across 86 pairs. The same color scale is used throughout. Diagonal cells are omitted.",PURPLE)
    ramp = LinearSegmentedColormap.from_list("value",["#A53617","#F4AC7E","#FAFBFA","#8DD9C9","#006354"])
    scale = Normalize(-.72,.72,clip=True)
    step=.453
    for i,text in enumerate(labels):
        y=5.68-step*i
        ax.text(.47,y,str(i+1),va="center",ha="left",size=10.2,weight="bold",color=MUTED)
        ax.text(.77,y,text,va="center",size=10.6)
    for j,(key,title,desc,color) in enumerate([("within","Within arrays","Mean of two correlations",BLUE),
               ("cross","Crossed arrays","One endpoint per array",PURPLE),("adaptive","Parent-weighted modes","Downweight sensitive patterns",TEAL)]):
        left = 3.04+4.15*j
        ax.text(left,6.76,title,weight="bold",size=13.2,color=color)
        ax.text(left,6.45,desc,size=10.4,color=MUTED)
        mat = np.zeros((8,8))
        for r in df.itertuples():
            a,b=names.index(r.program_a),names.index(r.program_b)
            mat[a,b]=mat[b,a]=getattr(r,key)
        for i in range(8):
            y=5.68-step*i
            ax.text(left+step*(i+.5),6.09,str(i+1),size=10.2,ha="center",va="center",weight="bold",color=MUTED)
            for h,v in enumerate(mat[i]):
                x = left+step*h
                highlight = (i,h) in ((3,4),(6,7))
                ax.add_patch(Rectangle((x,y-.222),.443,.443,fc=PALE if i==h else ramp(scale(v)),
                             ec="#C58711" if highlight else "none",lw=1.65 if highlight else 0))
                ax.text(x+.2215,y,"–" if i==h else f"{v:.2f}".replace("-0.00","0.00"),size=8.7,
                        ha="center",va="center",weight="bold" if highlight else "normal",
                        color="white" if abs(v)>.53 else INK)
    ax.plot([.45,15.0],[2.03]*2,lw=1,color=RULE)
    ax.text(.47,1.66,"Two prior links",size=11.5,weight="bold")
    examples = [(3,4,"Respiratory I and III / IV"),(6,7,"Splicing and chaperones")]
    for j,(a,b,label) in enumerate(examples):
        row = df[df.program_a.eq(names[a]) & df.program_b.eq(names[b])].iloc[0]
        y = 1.29-.36*j
        ax.text(.47,y,label,va="center",size=10.5)
        for i,key in enumerate(["within","cross","adaptive"]):
            ax.text(4.85+i*4.15,y,f"{row[key]:+.3f}",ha="center",va="center",size=11.5,weight="bold")
    ax.text(.47,.37,"Teal indicates positive and orange negative scores. Gold marks two previously highlighted links. The last two matrices measure repeatable rank covariance.",size=10.4,color=MUTED)
    return fig
