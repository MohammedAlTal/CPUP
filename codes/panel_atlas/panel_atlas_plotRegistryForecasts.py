import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Patch

from .response_figure_style import FAINT, INK, MUTED


def plot_registry_forecasts(summary):
    """Show which training arm had lower paired error within each panel family."""
    labels = {"A_manual": "Manual", "B_hallmark": "Hallmark", "C_collectri": "CollecTRI",
              "D_nmf": "Control NMF", "E_coresponse": "Co-response"}
    teal, violet = "#007E78", "#8541BB"
    fig = Figure(figsize=(10.4, 5), facecolor="white")
    fig.text(.045, .904, "Which training method had lower error across Norman panels?",
             weight="bold", size=15.3, color=INK)
    fig.text(.046, .835, "104 development pairs per panel   /   Five fixed folds   /   Each bar covers one family",
             size=10, color=MUTED)
    fig.legend(handles=[Patch(color=teal, label="Same half"), Patch(color=violet, label="Opposite half")],
               loc="center left", bbox_to_anchor=(.216, .73), ncol=2, frameon=False, prop={"size": 9.5})
    ax = fig.add_axes([.222, .233, .483, .439])
    ax.set_xlim(0, 1)
    ax.set_ylim(len(summary) - .5, -.5)
    ax.spines[:].set_visible(False)
    ax.set_yticks([])
    ax.set_xticks(np.arange(5) / 4, ["0%", "25%", "50%", "75%", "100%"])
    ax.tick_params(length=0, labelsize=8.5, colors=MUTED)
    ax.grid(axis="x", color=FAINT, lw=.7)
    ax.set_axisbelow(True)
    fig.text(.816, .72, "Same wins", size=9, weight="bold", color=INK, ha="center")
    fig.text(.923, .72, "Median Δ", size=9, weight="bold", color=INK, ha="center")
    for i, row in enumerate(summary.itertuples()):
        share = row.same_lower / row.programs
        ax.text(-.04, i, labels[row.family], va="center", ha="right", size=10.3, color=INK, weight="bold")
        ax.barh(i, share, height=.64, color=teal)
        ax.barh(i, 1 - share, left=share, height=.64, color=violet)
        for x, count in ((share / 2, row.same_lower), ((share + 1) / 2, row.opposite_lower)):
            ax.text(x, i, str(count), color="white", size=9.4, weight="bold", ha="center", va="center")
        ax.text(1.23, i, f"{row.same_lower} / {row.programs}", ha="center", va="center", size=10, color=INK)
        gap = f"{row.median_difference:+.5f}".replace("-", "−")
        ax.text(1.45, i, gap, ha="center", va="center", size=9.8, color=INK)
    fig.text(.046, .109, "Δ is the within-panel difference in standardized absolute error, same minus opposite. "
             "Negative values favor same-half training.", size=8.7, color=INK)
    fig.text(.046, .055, "Panels share genes and measurements. Co-response sets used these singles during construction. "
             "Counts describe overlapping definitions.", size=8.5, color=MUTED)
    return fig
