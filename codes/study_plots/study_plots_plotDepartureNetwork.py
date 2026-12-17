from matplotlib.patches import Circle, FancyBboxPatch
import pandas as pd

from .departure_canvas import BLUE, INK, MUTED, ORANGE, PALE, PURPLE, RULE, TEAL, departure_canvas


def plot_departure_network(base, screen):
    """Label the same four descriptive edges in both screens and show their independent checks."""
    norman = screen=="Norman"
    k = "N" if norman else "W"
    accent = BLUE if norman else PURPLE
    title = ("Four RNA correlations recur in the measured and predicted networks" if norman else
             "The same links weaken across separate measurements")
    subtitle = ("122 unique pairs   /   Mean signed scores across repeated predictions   /   Line width follows measured correlation"
                if norman else "86 pairs with two array orientations   /   Measured values use the separate second readout   /   Line width follows measured correlation")
    fig,ax = departure_canvas("Norman   /   K562 activation" if norman else "Wessels   /   THP-1 knockdown",
                            title,subtitle,accent)
    df = pd.read_csv(base/"edges.csv")
    filtered = df[df.stable & df.weakest.ge(.30)]
    data = pd.read_csv(base/"nodes.csv").query("screen==@screen and method=='partner' and reference=='measured'")
    n = data.set_index("program").markers
    coords = {"Glycolysis":(1.35,5.32), "Chaperones":(4.21,5.32), "Spliceosome":(7.07,5.32),
              "Proteasome":(9.93,5.32), "Complex I":(1.35,2.72), "Complexes III/IV":(4.21,2.72),
              "Ribosomal proteins":(7.07,2.72), "Translation factors":(9.93,2.72)}
    sequence = [("Glycolysis","Chaperones"),("Chaperones","Spliceosome"),
                ("Spliceosome","Proteasome"),("Complex I","Complexes III/IV")]
    edges = {frozenset((r.program_a,r.program_b)):r for r in filtered.itertuples()}
    if set(edges) != {frozenset(s) for s in sequence}:
        raise ValueError("Update the four-link layout after a change in the stability screen.")
    ax.text(.47,6.85,"Measured ρ above each line",size=12.2,color=TEAL,weight="bold")
    ax.text(3.88,6.85,"Predicted ρ below",size=12.2,color=PURPLE,weight="bold")
    ax.text(6.34,6.85,"Numbers inside nodes count RNA markers",size=11.2,color=MUTED)
    ax.plot([.45,10.85],[6.58]*2,lw=1.1,color=RULE)
    ax.add_patch(FancyBboxPatch((11.18,1.60),3.94,5.33,boxstyle="round,pad=.06,rounding_size=.14",lw=1.2,ec=RULE,fc=PALE))
    ax.text(11.41,6.47,"Shared hits" if norman else "Crossed readouts",size=14.2,color=accent,weight="bold")
    notes = (["Pairs with correctly signed hits","in both programs, out of all pairs","with labels in both programs."] if norman else
             ["Correlate one program in array 1","with the other in array 2, then","swap arrays and average both ρ."])
    for j,txt in enumerate(notes):
        ax.text(11.41,6.07-.245*j,txt,color=MUTED,size=10.7)
    for i,(a,b) in enumerate(sequence):
        r = edges[frozenset((a,b))]
        observed = getattr(r,k+"_measured")
        pred = getattr(r,k+"_partner")
        (x,y),(x2,_) = coords[a],coords[b]
        mid = (x+x2)/2
        if i in (1,3):
            ax.plot([x,x2],[y,y],lw=6.7+7*abs(observed),color="#ECB344",solid_capstyle="round")
        ax.plot([x,x2],[y,y],lw=1.5+7*abs(observed),color=TEAL if observed>0 else ORANGE,solid_capstyle="round")
        ax.text(mid,y+.19,f"{observed:+.2f}",color=TEAL,size=13.7,weight="bold",ha="center")
        ax.text(mid,y-.34,f"{pred:+.2f}",color=PURPLE,size=13.3,weight="bold",ha="center")
        label = ["Glycolysis / chaperones","Chaperones / splicing","Splicing / proteasome","Respiration I / III–IV"][i]
        value = f"{r.N_joint_hits} / {r.N_joint_measured}" if norman else f"{r.crossed_mean:+.3f}"
        h = 5.05-i*.58
        ax.plot([11.4,14.96],[h+.29]*2,lw=.85,color=RULE)
        ax.text(11.41,h,label,va="center",size=10.5,color=INK)
        ax.text(14.91,h,value,va="center",size=11.5,weight="bold",ha="right",color=accent)
    for label,(x,y) in coords.items():
        hue = TEAL if label in ("Glycolysis","Complex I","Complexes III/IV") else BLUE if label in ("Spliceosome","Ribosomal proteins","Translation factors") else PURPLE
        ax.add_patch(Circle((x,y),.37,fc=hue,ec="white",lw=2.6,zorder=3))
        ax.text(x,y,str(n[label]),ha="center",va="center",weight="bold",size=14,color="white",zorder=4)
        ax.text(x,y-.64,label,weight="bold",size=11.4,ha="center",color=INK)
    ax.text(8.50,2.72,"No qualifying link",ha="center",va="center",size=10,color=MUTED)
    for i,(text,color) in enumerate([("Energy metabolism",TEAL),("RNA and translation",BLUE),("Protein quality control",PURPLE)]):
        x = [.58,3.99,7.56][i]
        ax.add_patch(Circle((x,1.42),.075,fc=color,lw=0))
        ax.text(x+.16,1.42,text,va="center",size=10.7,color=MUTED)
    ax.text(11.41,2.62,"Read as co-response" if norman else "No joint recovery",size=11.7,weight="bold",color=accent)
    message = (["One pair can support several links.","Each line compares rankings across","pairs, with no causal direction."] if norman else
               ["Eight signed hits were recovered.","None occurred in two programs","under the same double knockdown."])
    for j,txt in enumerate(message):
        ax.text(11.41,2.28-.246*j,txt,size=10.3,color=MUTED)
    ax.plot([.45,15.16],[1.08]*2,color=RULE,lw=1)
    ax.plot([.50,.92],[.78]*2,lw=8,color="#ECB344")
    ax.plot([.50,.92],[.78]*2,lw=4,color=TEAL)
    ax.text(1.07,.73,"Gold outlines mark related protein assembly evidence. It does not validate these RNA correlations. None of the 28 links passes both replication checks.",size=10.45)
    ax.text(.48,.36,"Display rule   /   |ρ| ≥ 0.30 with the same sign in all five networks. Signs persist after dropping a parent or marker and adjusting for background.",size=10.6,color=MUTED)
    return fig
