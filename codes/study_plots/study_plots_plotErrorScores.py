import pandas as pd
from matplotlib.patches import Rectangle

from .departure_canvas import BLUE, INK, MUTED, PALE, PURPLE, RULE, TEAL, departure_canvas
from .error_estimates import METHODS


def plot_error_scores(base):
    """Compare the held-out error of every method with the repeatability of its edge ordering."""
    df = pd.read_csv(base/"summary.csv")
    fig,ax = departure_canvas("Disjoint cell measurements   /   50 allocations per screen",
        "Lower error did not make the network ranking more repeatable",
        "Each model used two groups of cells. We tested it on two other groups, then reversed their roles. Both halves contained the same perturbation pairs.")
    ax.text(.47,6.77,"Estimator",size=13,weight="bold")
    ax.text(.47,6.39,"Green marks the proposed rule.",size=10.7,color=TEAL)
    ax.text(.47,6.09,"Bold values mark lowest error.",size=10.7,color=MUTED)
    for col,(setting,study,color,ceiling) in enumerate([("primary","Wessels   /   28 links",PURPLE,.210),
                                                       ("norman","Norman   /   6 links",BLUE,.032)]):
        data = df[df.setting.eq(setting)].set_index("method")
        left = 3.82+5.77*col
        ax.plot([left,left+5.42],[7.08]*2,color=color,lw=2.6)
        ax.text(left,6.76,study,color=color,weight="bold",size=13.3)
        ax.text(left,6.39,"Held-out error ↓",size=11.6,weight="bold")
        ax.text(left+5.36,6.39,"Edge order ρ ↑",size=11.6,weight="bold",ha="right")
        ax.text(left,6.09,f"Bars run from 0 to {ceiling:.3f}",size=10.1,color=MUTED)
        ax.text(left+5.36,6.09,"Between fits",ha="right",size=10.1,color=MUTED)
        for j,(key,label) in enumerate(METHODS.items()):
            r = data.loc[key]
            y = 5.64-j*.442
            accent = TEAL if key=="adaptive" else color
            if not col:
                if key=="adaptive":
                    ax.add_patch(Rectangle((.38,y-.209),14.77,.418,lw=0,fc="#DDF3EE",zorder=-1))
                ax.text(.49,y,label,va="center",weight="bold" if key in ("within","adaptive","zero") else "normal",
                        color=TEAL if key=="adaptive" else INK,size=11.6)
            ax.add_patch(Rectangle((left,y-.081),2.76,.162,fc=PALE,lw=0))
            ax.add_patch(Rectangle((left,y-.081),2.76*r.mse/ceiling,.162,fc=accent,lw=0))
            ax.text(left+3.62,y,f"{r.mse:.4f}",va="center",ha="right",size=11.5,
                    weight="bold" if r.mse==data.mse.min() else "normal",color=INK)
            value = f"{r.rank_agreement:+.3f}" if pd.notna(r.rank_agreement) else f"—  ({int(r.rank_valid)}/50)"
            ax.text(left+5.36,y,value,va="center",ha="right",size=11.2,color=accent if key=="adaptive" else INK)
    for y in [5.88,1.82]:
        ax.plot([.46,15.04],[y,y],color=RULE,lw=1.1)
    ax.text(.47,1.41,"Error is mean squared distance to the held-out crossed rank scores. Within each screen, lower values indicate better estimates of repeatable co-response.",size=10.65)
    ax.text(.47,.98,"Order compares the two fitted rankings of links. A dash gives the number of allocations with a defined correlation when a fit produced all-zero edges.",size=10.65,color=MUTED)
    ax.text(.47,.52,"On Wessels, zero edges performed best. On Norman, a single scaling factor performed best. Neither experiment identifies causal direction.",size=11.3,weight="bold",color=INK)
    return fig
