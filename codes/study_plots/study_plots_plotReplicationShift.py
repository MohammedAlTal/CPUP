import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from .response_figure_style import INK, MUTED


def plot_replication_shift(root):
    """Display the distribution of each pair's gain and the stability of graph selection."""
    controls = pd.read_csv(root / "results/replication_controls/control-scores.csv").set_index("screen")
    fig = Figure(figsize=(13.8,7.6))
    green, orange = "#008471", "#C65820"
    fig.text(.045,.916,"Ridge reduced error in both screens. Neighbor selection varied.",fontsize=20,weight="bold")
    fig.text(.046,.855,"Separate five-fold fits on four programs   /   Sum only is a post hoc ridge fit without the parent difference and product.",
             fontsize=12,color=MUTED)
    for i,(screen,source,folder,color) in enumerate([
        ("Norman   /   K562","v1_freeze/development-predictions","graph_guided","#244FA2"),
        ("Wessels   /   THP-1","wessels_replication/ensemble","wessels_replication","#854578")]):
        table = pd.read_csv(root / "results" / (source+".csv"))
        err = table[["addition","ridge"]].sub(table.observed_shift,axis=0).abs().div(table.scale,axis=0)
        pair = err.groupby([table.target_a,table.target_b]).mean()
        change = (pair.addition-pair.ridge).sort_values().to_numpy()
        n = len(change)
        x = .064 + .485*i
        fig.text(x,.774,screen,color=color,fontsize=15,weight="bold")
        fig.text(x,.718,f"MAE      Addition  {pair.addition.mean():.4f}      Sum only  {controls.loc[screen.split()[0], 'sum_only']:.4f}      Ridge  {pair.ridge.mean():.4f}",
                 color=INK,fontsize=11.2,weight="bold")
        ax = fig.add_axes([x,.456,.404,.212])
        ax.axhline(0,color=INK,lw=.8)
        ax.bar(np.arange(n),change,color=np.where(change>0,green,orange),width=.91)
        ax.set_xlim(-.8,n-.2)
        ax.set_ylim(-.73,2.03)
        ax.set_yticks([-.5,0,.5,1,1.5,2])
        ax.tick_params(length=0, labelsize=9)
        ax.spines[["left","bottom"]].set_visible(False)
        ax.set_xticks([])
        ax.text(.02,.83,f"Ridge beat addition on {(change>0).sum()} of {n} pairs",transform=ax.transAxes,color=INK,weight="bold",fontsize=10.5)
        ax.text(.02,.67,"Lower error with ridge",transform=ax.transAxes,color=green,fontsize=10.2)
        ax.text(.02,.53,"Higher error with ridge",transform=ax.transAxes,color=orange,fontsize=10.2)
        ax.set_xlabel("Pairs ordered by reduction in standardized absolute error",fontsize=10)
        graph = pd.read_csv(root / "results" / folder / "contrasts.csv")
        graph = graph.query("panel_id == 'overall' and first == 'graph' and second == 'random'").set_index("scope")
        if i == 0:
            fig.text(.064,.343,"Does the strongest neighbor reduce error relative to a random choice?",fontsize=14,weight="bold")
        sub = fig.add_axes([x+.112,.15,.291,.143],xlim=(-.035,.035),ylim=(-.46,1.6))
        sub.axvline(0,color="#A9B7C3",lw=1,ls="--")
        for pos, scope in [(1,"development"),(0,"parent")]:
            row = graph.loc[scope]
            gain = -row.difference
            sub.plot([-row.upper_95,-row.lower_95],[pos,pos],lw=3.5,color=color,solid_capstyle="round")
            sub.plot(gain,pos,marker="D",markersize=7,color=color,mec="white",mew=1)
            sub.text(-.0375,pos,f"{gain:+.4f}",ha="right",va="center",weight="bold",color=color,fontsize=10)
        sub.set_xticks([-.03,-.015,0,.015,.03])
        sub.set_yticks([1,0],["Pair folds","Parent held out"])
        sub.tick_params(axis="y",length=0,pad=64,labelsize=9.7)
        sub.tick_params(axis="x",length=0,labelsize=9)
        sub.spines[["left","bottom"]].set_visible(False)
    fig.text(.064,.064,"Positive values favor the strongest neighbor. Lines show paired 95% resampling ranges conditional on the fitted forecasts.",fontsize=10.4,color=MUTED)
    fig.text(.064,.028,"Parent holdouts exclude every training double containing one parent. Its measured single response remains available.",fontsize=10.4,color=MUTED)
    return fig
