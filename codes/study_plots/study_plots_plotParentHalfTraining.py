import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FuncFormatter

from .ensemble_display import PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_parent_half_training(errors, contrasts):
    """Pair labeled forecast errors with the signed error gaps and pair-bootstrap ranges."""
    panels = [*PRIMARY_PROGRAMS, "overall"]
    frame = errors.loc[errors.scope.eq("development")]
    scores = frame.pivot(index="panel_id", columns="model", values="standardized_mae").loc[panels]
    compare = contrasts.loc[contrasts.scope.eq("development") & contrasts["first"].eq("same")]
    compare = compare.set_index("panel_id").loc[panels]
    total = compare.loc["overall"]
    teal, violet, pale = "#007E78", "#8541BB", "#EDF5F7"
    fig = Figure(figsize=(11.3, 5.9), facecolor="white")
    fig.text(.036, .915, "Which parent cells should define the training residual?",
             size=17, weight="bold", color=INK)
    fig.text(.037, .854, "Norman K562   /   104 development pairs   /   Five held-out folds   /   Identical features and ridge penalty",
             size=10.2, color=MUTED)
    fig.add_artist(Line2D([.036, .965], [.81, .81], transform=fig.transFigure, color=FAINT))
    fig.text(.037, .747, "A   Error against measured doubles", size=11.4, weight="bold", color=INK)
    fig.text(.565, .747, "B   Same minus opposite error", size=11.4, weight="bold", color=INK)
    fig.legend(handles=[Patch(color=teal, label="Same half"), Patch(color=violet, label="Opposite half")],
               frameon=False, ncol=2, loc="center left", bbox_to_anchor=(.174, .694),
               borderaxespad=0, handlelength=1.1, prop={"size": 9})
    fig.text(.565, .684, "Lower with same half", size=8.7, color=teal, weight="bold")
    fig.text(.867, .684, "Lower with opposite", size=8.7, color=violet, ha="right", weight="bold")
    fig.text(.923, .684, "Difference", size=8.7, color=MUTED, ha="center")
    left = fig.add_axes([.181, .267, .327, .393])
    right = fig.add_axes([.565, .267, .302, .393])
    fig.add_artist(Rectangle((.034, .267), .931, .393 / 5, transform=fig.transFigure,
                             facecolor=pale, edgecolor="none", zorder=-1))
    for ax in (left, right):
        ax.patch.set_visible(False)
        ax.set_ylim(4.5, -.5)
        ax.spines[:].set_visible(False)
        ax.set_yticks([])
        ax.tick_params(length=0, labelsize=8.6, colors=MUTED, pad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="x", linewidth=.65, color=FAINT)
    left.set_xlim(0, .74)
    left.set_xticks([0, .2, .4, .6])
    left.set_xlabel("Mean standardized absolute error", labelpad=7, color=INK, size=9)
    for index, panel in enumerate(panels):
        left.text(-.038, index, PANEL_LABELS.get(panel, "All programs"), va="center", ha="right",
                  transform=left.get_yaxis_transform(), size=9.3, color=INK,
                  weight="bold" if panel == "overall" else "normal")
    for name, offset, shade in (("same", -.165, teal), ("opposite", .165, violet)):
        bars = left.barh(np.arange(5) + offset, scores[name], height=.267, color=shade)
        left.bar_label(bars, fmt="%.4f", padding=3, size=8.2, color=INK)
    right.set_xlim(-.10, .05)
    right.set_xticks([-.10, -.05, 0, .05])
    right.xaxis.set_major_formatter(FuncFormatter(lambda x, _: "0" if x == 0 else f"{x:+.2f}".replace("-", "−")))
    right.axvline(0, color=MUTED, lw=1.1, ls=(0, (3, 2)))
    right.set_xlabel("Paired difference in standardized error", labelpad=7, color=INK, size=9)
    for i, row in enumerate(compare.itertuples()):
        shade = teal if row.first_minus_second < 0 else violet
        right.hlines(i, row.bootstrap_p025, row.bootstrap_p975, lw=2, color=shade)
        right.vlines([row.bootstrap_p025, row.bootstrap_p975], i - .09, i + .09, color=shade, lw=1.1)
        right.plot(row.first_minus_second, i, marker="D", ms=7, mec="white", mew=.8, color=shade)
        right.text(1.185, i, f"{row.first_minus_second:+.4f}".replace("-", "−"),
                   transform=right.get_yaxis_transform(), ha="center", va="center", color=INK, size=9, weight="bold")
    fig.text(.036, .104, f"Same-half training had lower average error on {total.first_wins:.0f} of 104 pairs. "
             "Both models used full single responses at prediction time.", size=9.4, weight="bold", color=INK)
    fig.text(.036, .053, "Lines span the middle 95% of 10,000 paired bootstrap estimates. "
             "Pairs can share parents, and predictions are held fixed during resampling.", size=8.6, color=MUTED)
    return fig
