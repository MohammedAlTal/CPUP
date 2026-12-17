import numpy as np
from matplotlib.patches import Patch

from .ensemble_display import PRIMARY_PROGRAMS
from .response_figure_style import INK, MUTED, PANEL_LABELS, FAINT
from .variance_figure import FIXED, VARIABLE, PURPLE, ORANGE, variance_figure


def plot_variance_accuracy(summary, predictions):
    """Compare measured-double error and decompose the mean forecast variance of each program."""
    fig = variance_figure("Allowing variance to differ by pair barely changed forecast error",
                          "Norman K562   /   104 held-out development pairs   /   Five folds   /   Four RNA programs")
    fig.text(.038, .746, "A   Mean absolute error", size=11.6, color=INK, weight="bold")
    fig.text(.56, .746, "B   Estimated sources of predictive variance", size=11.6, color=INK, weight="bold")
    panels = [*PRIMARY_PROGRAMS, "all"]
    frame = summary.loc[summary.scope.isin(["panel_id", "overall"])]
    error = frame.pivot(index="group", columns="model", values="mae").loc[panels]
    fig.legend(handles=[Patch(color=FIXED, label="Fixed variance"), Patch(color=VARIABLE, label="Variable variance")],
               loc="center left", bbox_to_anchor=(.167, .68), ncol=2, handlelength=1.1, frameon=False,
               prop={"size": 8.8}, columnspacing=1.2)
    components = ["parent_variance", "planned_double_variance", "remaining_variance"]
    colors = [PURPLE, ORANGE, "#426178"]
    fig.legend(handles=[Patch(color=c, label=t) for c, t in zip(colors, ["Parent singles", "Double sample", "Remainder"])],
               loc="center left", bbox_to_anchor=(.551, .68), ncol=3, handlelength=1.1, frameon=False,
               prop={"size": 8.8}, columnspacing=1.2)
    left = fig.add_axes([.18, .258, .32, .39])
    right = fig.add_axes([.56, .258, .397, .39])
    for ax in (left, right):
        ax.set_ylim(4.5, -.5)
        ax.set_yticks([])
        ax.set_axisbelow(True)
        ax.tick_params(length=0, colors=MUTED, labelsize=8.4, pad=5)
        ax.spines[:].set_visible(False)
        ax.axhline(3.5, color=FAINT, lw=1)
    left.set_xlim(0, .74)
    left.set_xticks([0, .2, .4, .6])
    left.set_xlabel("Standardized error  ·  lower is better", color=INK, size=9, labelpad=6)
    left.grid(axis="x", color=FAINT, lw=.65)
    for i, panel in enumerate(panels):
        left.text(-.037, i, PANEL_LABELS.get(panel, "All programs"), transform=left.get_yaxis_transform(),
                  ha="right", va="center", size=9.6, color=INK, weight="bold" if i == 4 else "normal")
    for model, shade, offset in (("fixed", FIXED, -.17), ("variable", VARIABLE, .17)):
        bars = left.barh(np.arange(5) + offset, error[model], height=.27, color=shade)
        left.bar_label(bars, fmt="%.4f", padding=3, color=INK, size=8.3)
    amounts = predictions.groupby("panel_id")[components].mean()
    amounts.loc["all"] = predictions[components].mean()
    shares = amounts.div(amounts.sum(axis=1), axis=0).loc[panels].to_numpy()
    right.set_xlim(0, 1)
    right.set_xticks([0, .25, .5, .75, 1], ["0%", "25%", "50%", "75%", "100%"])
    right.set_xlabel("Share of mean variance  ·  variable model", color=INK, size=9, labelpad=6)
    start = np.zeros(5)
    for values, color in zip(shares.T, colors):
        bars = right.barh(np.arange(5), values, left=start, color=color, height=.63)
        right.bar_label(bars, labels=[f"{v:.0%}" for v in values], label_type="center",
                        color="white", weight="bold", size=8.3)
        start += values
    fig.text(.038, .1, "Each forecast uses the same three parent features. "
             "The variable model weights training pairs by their estimated precision.", size=9.2, color=INK)
    fig.text(.038, .048, "Measurement estimates use 300 cell resamples and a planned double sample of 250 cells. "
             "The remainder includes unexplained variation and model error.", size=8.6, color=MUTED)
    return fig
