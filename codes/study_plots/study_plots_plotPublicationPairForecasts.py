from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from .ensemble_display import MODEL_LABELS, PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_publication_pair_forecasts(root: Path) -> Figure:
    """Plot frozen test errors, development split-half disagreement and the paired penalty comparison."""
    results = Path(root) / "results"
    test = results / "v1_test"
    freeze = results / "v1_freeze"
    metrics = pd.read_csv(test / "model-metrics.csv")
    overall = metrics.loc[metrics.panel_id.eq("all_primary")].sort_values("rank")
    weights = pd.read_csv(freeze / "weights.csv")
    weights = weights.loc[weights.outer_fold.eq(0)].set_index("panel_id").loc[list(PRIMARY_PROGRAMS)]
    contrasts = []
    for name, directory in (("Development", freeze / "development"), ("Test", test)):
        comparisons = pd.read_csv(directory / "paired-comparisons.csv")
        penalty = comparisons.loc[comparisons.model.eq("repeatability_blend") &
                                  comparisons.comparator.eq("program_blend")].iloc[0]
        contrasts.append((name, penalty))

    blue, teal, orange, violet = "#3768AE", "#087E83", "#BD5421", "#83428F"
    fig = Figure(figsize=(8.6, 5.65), facecolor="white")
    fig.text(.046, .936, "Forecasting the response to double activation", fontsize=17, color=INK, weight="bold")
    fig.text(.047, .891, "Norman K562 CRISPRa   ·   Four RNA programs   ·   Whole gene pairs held out",
             fontsize=9.2, color=MUTED)
    fig.add_artist(Line2D([.046, .957], [.865, .865], transform=fig.transFigure, color=FAINT, lw=.8))

    for x, y, letter, title in [
        (.046, .814, "A", "Error on 27 held-out pairs"),
        (.544, .814, "B", "Forecast disagreement between halves"),
        (.046, .287, "C", "Change in forecast error after adding the penalty"),
    ]:
        fig.text(x, y, letter, weight="bold", color=blue, fontsize=12)
        fig.text(x + .030, y, title, weight="bold", color=INK, fontsize=10.6)

    # Full-length bars preserve the zero origin; exact labels resolve the closely spaced models.
    ranking = fig.add_axes([.202, .423, .270, .343])
    labels = {**MODEL_LABELS, "ridge": "Ridge correction", "program_blend": "Ordinary blend",
              "repeatability_blend": "Penalized blend"}
    highlights = {"ridge": blue, "repeatability_blend": teal, "program_blend": violet, "addition": orange}
    ys = np.arange(len(overall))
    ranking.barh(ys, overall.standardized_mae, height=.62,
                 color=[highlights.get(name, "#A7B9C6") for name in overall.model], zorder=2)
    for y, row in zip(ys, overall.itertuples()):
        ranking.text(row.standardized_mae + .025, y, f"{row.standardized_mae:.4f}", va="center",
                     color=INK, fontsize=7.3)
    ranking.set_yticks(ys, [labels[key] for key in overall.model], fontsize=8)
    maximum = overall.standardized_mae.max()
    ranking.set_xlim(0, maximum * 1.24)
    ranking.set_ylim(len(overall) - .55, -.55)
    ranking.set_xticks([0, .4, .8, 1.2])
    ranking.set_xlabel("Mean standardized absolute error", fontsize=8.3, color=INK, labelpad=4)
    ranking.tick_params(axis="x", colors=MUTED, labelsize=7.5, length=0, pad=3)
    ranking.tick_params(axis="y", length=0, pad=5, colors=INK)
    ranking.spines[:].set_visible(False)
    ranking.grid(axis="x", color=FAINT, lw=.65, zorder=0)
    ranking.set_axisbelow(True)

    # A common color scale permits direct comparison of the squared discrepancies across programs.
    fig.text(.574, .770, "Final fit on 104 development pairs", color=MUTED, fontsize=8.1)
    heat = fig.add_axes([.533, .425, .442, .295])
    heat.set_xlim(0, 1)
    heat.set_ylim(4, 0)
    heat.axis("off")
    measures = weights[["mean_half_discrepancy_program_weight", "mean_half_discrepancy_repeatability_weight"]]
    color = LinearSegmentedColormap.from_list("half_disagreement", ["#EEF7F6", "#8CD0C1", "#066967"])
    normalize = Normalize(vmin=0, vmax=measures.to_numpy().max())
    for x, text_value in ((.451, "Ordinary"), (.643, "Penalized"), (.873, "Reduction")):
        heat.text(x, -.20, text_value, ha="center", va="bottom", fontsize=7.8,
                  weight="bold", color=MUTED, clip_on=False)
    for i, (program, row) in enumerate(measures.iterrows()):
        original, penalized = row
        heat.text(.02, i + .5, PANEL_LABELS[program], va="center", fontsize=7.9, color=INK)
        for x, value in ((.451, original), (.643, penalized)):
            heat.add_patch(Rectangle((x - .092, i + .06), .184, .88, color=color(normalize(value)), lw=0))
            heat.text(x, i + .5, f"{value:.4f}", va="center", ha="center", fontsize=7.7,
                      color="white" if normalize(value) > .88 else "#071520")
        heat.text(.873, i + .5, f"{100 * (1 - penalized / original):.1f}%", va="center", ha="center",
                  weight="bold", fontsize=8.3, color=teal)
    fig.text(.549, .383, "Darker cells indicate larger mean squared differences", fontsize=7.6, color=MUTED)
    fig.text(.549, .357, "between forecasts from two halves of each parent single.", fontsize=7.6, color=MUTED)

    fig.add_artist(Line2D([.046, .957], [.332, .332], transform=fig.transFigure, color=FAINT, lw=.8))
    fig.text(.077, .251, "Ordinary minus penalized error. Positive values favor the penalty.",
             fontsize=8, color=MUTED)
    forest = fig.add_axes([.248, .096, .388, .112])
    minimum = min(row.bootstrap_p025 for _, row in contrasts)
    maximum = max(row.bootstrap_p975 for _, row in contrasts)
    forest.set_xlim(minimum - .0018, maximum + .0018)
    forest.axvline(0, ls=(0, (2.4, 2.4)), lw=.9, color="#7C8D98", zorder=1)
    for i, (name, row) in enumerate(contrasts):
        shade = violet if name == "Development" else teal
        forest.hlines(i, row.bootstrap_p025, row.bootstrap_p975, lw=2.6, color=shade)
        forest.vlines([row.bootstrap_p025, row.bootstrap_p975], i - .105, i + .105, lw=1.2, color=shade)
        forest.plot(row.mean_standardized_advantage, i, marker="D" if name == "Test" else "s",
                    ms=5.5, markeredgecolor="white", markeredgewidth=.6, color=shade)
        fig.text(.660, .096 + .112 * (.75 - .5 * i),
                 f"{row.mean_standardized_advantage:+.4f}   [{row.bootstrap_p025:+.4f}, {row.bootstrap_p975:+.4f}]",
                 va="center", fontsize=8.15, color=INK, weight="bold" if name == "Test" else "normal")
    forest.set_ylim(1.5, -.5)
    forest.set_yticks([0, 1], [f"{name} ({int(row.n_pairs)} pairs)" for name, row in contrasts], fontsize=8.2)
    forest.set_xticks([-.005, 0, .005, .010], ["−0.005", "0", "+0.005", "+0.010"])
    forest.tick_params(axis="x", labelsize=7.2, colors=MUTED, pad=2, length=0)
    forest.tick_params(axis="y", length=0, colors=INK, pad=6)
    forest.spines[:].set_visible(False)
    fig.text(.660, .218, "Mean gain [95% paired bootstrap]", color=MUTED, fontsize=7.8, weight="bold")
    fig.text(.047, .025, "Intervals resample gene pairs within each set. Some pairs share a parent target.",
             color=MUTED, fontsize=7.7)
    return fig
