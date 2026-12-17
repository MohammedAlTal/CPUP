import numpy as np
from matplotlib.lines import Line2D

from .ensemble_display import PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS
from .variance_figure import FIXED, VARIABLE, ORANGE, variance_figure


def plot_variance_example(scores):
    """Place the four measured DUSP9 and SNAI1 outcomes beside both 90% prediction intervals."""
    pair = scores.loc[scores.target_a.eq("DUSP9") & scores.target_b.eq("SNAI1")]
    table = pair.set_index(["panel_id", "model"], verify_integrity=True)
    fig = variance_figure("DUSP9 + SNAI1   /   Both forecasts missed the G1/S decline",
                          f"Illustrative development pair   /   {int(pair.n_cells.iloc[0])} double-activation cells"
                          "   /   Lane-matched RNA shifts relative to controls")
    handles = [Line2D([], [], color=c, marker="|", markersize=12, markeredgewidth=2.3, lw=2.2, label=label)
               for c, label in [(FIXED, "Fixed variance"), (VARIABLE, "Variable variance")]]
    handles.append(Line2D([], [], marker="D", color=ORANGE, lw=0, ms=6, label="Measured double"))
    fig.legend(handles=handles, ncol=3, frameon=False, loc="center left", bbox_to_anchor=(.029, .73),
               prop={"size": 9.2}, columnspacing=1.7)
    ax = fig.add_axes([.19, .257, .496, .402])
    ax.set_xlim(-.86, 2.48)
    ax.set_xticks(np.arange(-.5, 2.5, .5))
    ax.set_ylim(3.5, -.5)
    ax.set_yticks([])
    ax.tick_params(length=0, pad=6, labelsize=8.8, colors=MUTED)
    ax.set_xlabel("RNA program shift (log₂)", size=9.5, color=INK, labelpad=5)
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", color=FAINT, lw=.7)
    ax.axvline(0, lw=1.05, ls=(0, (3, 2)), color=MUTED)
    for x, name, shade in [(1.09, "Fixed", FIXED), (1.27, "Variable", VARIABLE), (1.475, "Measured", ORANGE)]:
        ax.text(x, 1.128, name, transform=ax.transAxes, ha="center", color=shade, weight="bold", size=9.4)
    for i, panel in enumerate(PRIMARY_PROGRAMS):
        ax.text(-.043, i, PANEL_LABELS[panel], transform=ax.get_yaxis_transform(),
                ha="right", va="center", color=INK, size=9.5, weight="bold")
        measured = table.loc[(panel, "fixed"), "observed_log2"]
        for name, dy, color, tx in (("fixed", -.15, FIXED, 1.09), ("variable", .15, VARIABLE, 1.27)):
            row = table.loc[(panel, name)]
            y = i + dy
            ax.plot([row.lower_90_log2, row.upper_90_log2], [y, y], color=color, lw=2, solid_capstyle="round")
            ax.vlines(row.prediction_log2, y - .107, y + .107, color=color, lw=2.6)
            ax.text(tx, i, f"{row.prediction_log2:+.3f}".replace("-", "−"), transform=ax.get_yaxis_transform(),
                    size=9.5, color=INK, ha="center", va="center")
        ax.vlines(measured, i - .276, i + .276, color=ORANGE, lw=1.25)
        ax.plot(measured, i, marker="D", color=ORANGE, ms=6, mec="white", mew=.55)
        ax.text(1.475, i, f"{measured:+.3f}".replace("-", "−"), transform=ax.get_yaxis_transform(),
                size=9.5, color=ORANGE, weight="bold", ha="center", va="center")
    fig.text(.038, .105, "Each line spans a 90% prediction interval. The short tick is the forecast. "
             "The diamond marks the observed shift.", weight="bold", size=9.1, color=INK)
    fig.text(.038, .05, "This pair was selected after reviewing earlier prediction errors. "
             "Both targets received an activation assignment. Downstream RNA responses varied in direction.",
             size=8.5, color=MUTED)
    return fig
