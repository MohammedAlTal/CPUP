import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .response_figure_style import FAINT, INK, MUTED


def panel_registry_figure(screen: pd.DataFrame) -> Figure:
    """Show family quartiles and compare each proposed set with its overlapping manual alternative."""
    fig = Figure(figsize=(11.6, 5.6), facecolor="white")
    fig.text(.037, .914, "How consistently do Norman panels rank the 105 single activations?",
             fontsize=16.2, weight="bold", color=INK)
    fig.text(.038, .851, "For each panel, repeatability is the median Spearman ρ between cell halves across ten splits.",
             fontsize=10.2, color=MUTED)
    fig.add_artist(Line2D([.038, .964], [.802, .802], transform=fig.transFigure, color=FAINT, lw=1))
    fig.text(.038, .731, "A   Repeatability by panel family", size=11.5, weight="bold", color=INK)
    fig.text(.038, .672, "Bars span the middle 50% of panels. White ticks mark medians.", size=8.9, color=MUTED)
    fig.text(.535, .731, "B   Proposed and broader manual panels", size=11.5, weight="bold", color=INK)
    fig.text(.535, .672, "Orange shows each proposal. Blue shows its broader manual panel.", size=8.9, color=MUTED)
    left = fig.add_axes([.205, .257, .252, .359])
    right = fig.add_axes([.737, .257, .215, .359])
    families = [
        ("A_manual", "Manual", "#116DA7"), ("B_hallmark", "Hallmark", "#058375"),
        ("C_collectri", "CollecTRI", "#56627F"), ("D_nmf", "Control NMF", "#754FA9"),
        ("E_coresponse", "Co-response*", "#B63667"),
    ]
    labels = []
    for y, (family, label, color) in enumerate(families):
        values = screen.loc[screen.family.eq(family), "median_cell_half_rho"].dropna()
        low, mid, high = values.quantile([.25, .5, .75])
        labels.append(f"{label}  ({len(values)})")
        left.barh(y, high - low, height=.49, left=low, color=color)
        left.vlines(mid, y - .24, y + .24, lw=2.1, color="white")
        left.text(1.03, y, f"{mid:.3f}", transform=left.get_yaxis_transform(), va="center", fontsize=9,
                  weight="bold", color=INK)
    left.set_yticks(range(5), labels)
    left.set_ylim(4.5, -.5)
    left.set_xlabel("Median cell-half ρ across panels", labelpad=7, size=9.2)
    program_names = ["late_cell_cycle", "cellcycle_G2M", "er_folding_quality_control", "unfolded_protein_response"]
    subset = screen.set_index("program").loc[program_names]
    labels = ["Late cycle", "G2/M", "ER folding", "Unfolded protein response"]
    positions = [0, .86, 2.25, 3.11]
    bars = right.barh(positions, subset.median_cell_half_rho, height=.6, color=["#B7591E", "#116DA7"] * 2)
    right.bar_label(bars, fmt="%.3f", padding=4, weight="bold", size=9, color=INK)
    right.set_yticks(positions, [f"{name}  ({n} genes)" for name, n in zip(labels, subset.eligible_genes)])
    right.set_ylim(3.68, -.57)
    right.set_xlabel("Cell-half ρ for each panel", labelpad=7, size=9.2)
    for axis in (left, right):
        axis.set_xlim(0, 1)
        axis.set_xticks([0, .2, .4, .6, .8, 1.])
        axis.spines[:].set_visible(False)
        axis.set_axisbelow(True)
        axis.grid(axis="x", color=FAINT, lw=.75)
        axis.tick_params(axis="both", length=0, labelsize=8.8, pad=5)
    fig.text(.038, .104, "* Co-response panels were learned from these same singles. Family counts include all lists with at least four eligible genes.",
             color=MUTED, fontsize=8.7)
    fig.text(.038, .052, "The broader G2/M panel shares three of six late-cycle genes. The unfolded protein response panel includes all six ER folding genes.",
             color=MUTED, fontsize=8.7)
    return fig
