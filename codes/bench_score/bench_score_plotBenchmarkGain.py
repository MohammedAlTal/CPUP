import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import INK, MUTED


def plot_benchmark_gain(root):
    """Decompose distance gains and show direction agreement separately on the same five splits."""
    path = root / "results/published_benchmark"
    diagnostics = pd.read_csv(path / "diagnostics.csv").set_index("method")
    scores = pd.read_csv(path / "split-ranking.csv")
    contrasts = pd.read_csv(path / "contrasts.csv")
    base, simple, full = diagnostics.l2.loc[["additive_model", "sum_only_ridge", "cdse_ridge"]]
    frac = (base-simple) / (base-full)
    fig = Figure(figsize=(13, 7.5))
    navy, green, gold = "#26539A", "#007B69", "#B5521D"
    fig.text(.046,.915,"What accounts for the improvement over addition?", fontsize=21, weight="bold")
    fig.text(.047,.859,"Published Norman splits   /   Mean distance across 1,000 genes   /   Simpler controls fitted after the main comparison",
             fontsize=11.5, color=MUTED)
    ax = fig.add_axes([.05,.57,.9,.22],xlim=(0,1),ylim=(0,1))
    ax.axis("off")
    ax.text(0,.84, f"{frac:.1%} of the L2 gain comes from fitting the sum alone", fontsize=16, color=navy, weight="bold")
    for start, width, c in [(0, frac, navy),(frac,1-frac,green)]:
        ax.add_patch(Rectangle((start,.44),width,.22,fc=c, ec="white", lw=1.5))
    ax.text(0,.22,f"Addition    {base:.4f}",fontsize=12,weight="bold",color=MUTED)
    ax.text(.50,.22,f"Sum-only ridge    {simple:.4f}",ha="center",fontsize=12,weight="bold",color=navy)
    ax.text(1,.22,f"Three-feature ridge    {full:.4f}",ha="right",fontsize=12,color=green,weight="bold")
    ax.text(0,0,"The extra features are the absolute parent difference and product. Their additional gain has a 95% range spanning zero.",
            color=MUTED,fontsize=10.9)
    for i, (key,title) in enumerate([("l2","A    L2 reduction"), ("pearson_delta","B    Pearson Δ gain")]):
        left = .067 + i*.49
        panel = fig.add_axes([left,.205,.396,.245])
        wide = scores.pivot(index="seed", columns="method", values=key)
        diff = (wide.cdse_ridge-wide.additive_model) * (1 if i else -1)
        row = contrasts.query("second == 'additive_model' and metric == @key").iloc[0]
        x = np.arange(5)
        panel.set_title(f"{title}    /    {row.first_wins_splits} of 5 splits favor ridge",loc="left",
                        fontweight="bold",fontsize=12.3,pad=11)
        panel.axhline(0,color="#869CA9",lw=1)
        panel.bar(x,diff,color=[green if y>=0 else gold for y in diff],width=.63)
        panel.set_ylim(min(0, diff.min())*1.36, diff.max()*1.35)
        panel.set_xticks(x,[f"Split {j+1}" for j in x])
        panel.tick_params(length=0, labelsize=10)
        panel.spines[["left","bottom"]].set_visible(False)
        panel.set_yticks([])
        for j, d in enumerate(diff):
            panel.annotate(f"{d:+.5f}" if i else f"{d:+.3f}",(j,d),xytext=(0,4 if d>=0 else -4),
                           textcoords="offset points",ha="center",va="bottom" if d>=0 else "top",
                           fontsize=10.3,weight="bold",color=green if d>=0 else gold)
        bounds = (row.lower_95, row.upper_95) if i else (-row.upper_95,-row.lower_95)
        fig.text(left,.121, f"Mean gain  {diff.mean():+.5f}     95% range  [{bounds[0]:+.5f}, {bounds[1]:+.5f}]",
                 fontsize=10.8,weight="bold",color=INK)
    fig.text(.05,.042,"Positive values favor three-feature ridge over addition. Ranges group repeat observations by pair (122 pairs). Splits share parents and training data.",
             fontsize=10, color=MUTED)
    return fig
