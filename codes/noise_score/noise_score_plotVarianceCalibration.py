import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import Patch, Rectangle

from .response_figure_style import FAINT, INK, MUTED
from .variance_figure import FIXED, VARIABLE, ORANGE, variance_figure
from .variance_losses import LEVELS


def plot_variance_calibration(summary):
    """Label empirical coverage against nominal levels and stratify 90% coverage by cell count."""
    fig = variance_figure("Both models missed more often in pairs with fewer than 150 cells",
                          "Norman K562   /   416 predictions from 104 development pairs   /   "
                          "Each interval covers one program in one pair")
    fig.text(.038, .743, "A   How often did the interval cover the result?", size=11.1, weight="bold", color=INK)
    fig.text(.531, .743, "B   90% interval coverage by sample size", size=11.1, weight="bold", color=INK)
    table = fig.add_axes([.04, .257, .405, .405])
    table.set(xlim=(0, 3), ylim=(4, 0))
    table.set_axis_off()
    for x, name, color in zip([.5, 1.5, 2.5], ["Target", "Fixed", "Variable"], [MUTED, FIXED, VARIABLE]):
        table.text(x, -.2, name, ha="center", va="center", color=color, size=9.7, weight="bold")
    rates = summary.loc[summary.scope.eq("overall")].set_index("model")
    cmap = LinearSegmentedColormap.from_list("gap", ["#F5AF88", "#F4F6F8", "#8FCFC6"])
    norm = TwoSlopeNorm(vmin=-.1, vcenter=0, vmax=.1)
    for i, level in enumerate(LEVELS):
        table.text(.5, i + .5, f"{level}%", ha="center", va="center", weight="bold", color=INK, size=11)
        for x, model in enumerate(("fixed", "variable"), start=1):
            rate = rates.loc[model, f"coverage_{level}"]
            table.add_patch(Rectangle((x + .012, i + .035), .976, .93, color=cmap(norm(rate - level / 100))))
            table.text(x + .5, i + .5, f"{rate:.1%}", ha="center", va="center", size=11.3, color=INK, weight="bold")
    table.text(0, 4.53, "Orange falls short of target", size=8.5, color=ORANGE, weight="bold")
    table.text(3, 4.53, "Teal exceeds target", size=8.5, color=VARIABLE, ha="right", weight="bold")
    fig.legend(handles=[Patch(color=FIXED, label="Fixed"), Patch(color=VARIABLE, label="Variable")],
               loc="center left", bbox_to_anchor=(.611, .681), ncol=2, handlelength=1.1, columnspacing=1.4,
               frameon=False, prop={"size": 8.8})
    ax = fig.add_axes([.629, .266, .321, .38])
    bands = ["<150", "150–299", "300+"]
    by_depth = summary.loc[summary.scope.eq("depth_band")]
    counts = by_depth.loc[by_depth.model.eq("fixed")].set_index("group").loc[bands, "pairs"]
    ax.set_ylim(2.5, -.5)
    ax.set_xlim(0, 1.16)
    ax.set_xticks([0, .3, .6, .9], ["0%", "30%", "60%", "90%"])
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, labelsize=8.7, colors=MUTED, pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=FAINT, lw=.6)
    for i, (band, count) in enumerate(counts.items()):
        ax.text(-.035, i - .1, f"{band} cells", ha="right", va="center", size=9.5,
                color=INK, weight="bold", transform=ax.get_yaxis_transform())
        ax.text(-.035, i + .165, f"{count} pairs", ha="right", va="center", size=8.3,
                color=MUTED, transform=ax.get_yaxis_transform())
    for name, offset, color in (("fixed", -.169, FIXED), ("variable", .169, VARIABLE)):
        values = by_depth.loc[by_depth.model.eq(name)].set_index("group").loc[bands, "coverage_90"]
        ax.barh(np.arange(3) + offset, values, color=color, height=.27)
        for i, value in enumerate(values):
            ax.text(1.02, i + offset, f"{value:.1%}", color=INK, size=8.9, weight="bold", va="center")
    ax.axvline(.9, color=INK, ls=(0, (2, 2)), lw=1.1)
    small = by_depth.loc[by_depth.group.eq("<150")].set_index("model")
    hits = (small.coverage_90 * small.forecasts).round().astype(int)
    fig.text(.038, .101, f"Among the {small.loc['fixed', 'forecasts']} forecasts for the smallest samples, "
             f"fixed intervals covered {hits.fixed} observations and variable intervals covered {hits.variable}.",
             color=INK, size=9.2, weight="bold")
    fig.text(.038, .049, "The variable model assumed 250 cells per future double. "
             "Actual counts were used only to group held-out results. The four programs share each pair.", color=MUTED, size=8.7)
    return fig
