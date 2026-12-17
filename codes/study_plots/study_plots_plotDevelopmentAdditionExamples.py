import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .response_figure_style import FAINT, INK, MUTED, PANEL_COLORS, PANEL_LABELS


def plot_development_addition_examples(comparisons: pd.DataFrame, pair_errors: pd.DataFrame) -> Figure:
    """Compare measured and additive scores for named development pairs selected by their overall errors."""
    ranking = pair_errors.sort_values(["standardized_mae", "target_a", "target_b"]).reset_index(drop=True)
    examples = [(0, "Lowest error"), ((len(ranking) - 1) // 2, "Lower median"), (len(ranking) - 1, "Highest error")]
    panel_ids = [p for p in PANEL_LABELS if p in set(comparisons["panel_id"])]
    figure = Figure(figsize=(14, 6.25))
    navy = "#194f70"
    figure.add_artist(Rectangle((0.030, 0.852), 0.006, 0.099, transform=figure.transFigure,
                                facecolor=navy, edgecolor="none"))
    figure.text(0.048, 0.912, "Where do observed double responses depart from addition?",
                size=21, weight="bold", color=navy)
    figure.text(0.048, 0.855, f"Three development pairs selected by their overall standardized absolute error "
                f"from {len(ranking)} pairs", size=11.5, color=MUTED)
    selected = []
    for idx, label in examples:
        pair = ranking.iloc[idx]
        rows = comparisons.loc[comparisons["target_a"].eq(pair.target_a) & comparisons["target_b"].eq(pair.target_b)]
        selected.append((label, idx, pair, rows.set_index("panel_id").loc[panel_ids]))
    bound = max(0.06, 1.08 * max(frame["residual"].abs().max() for _, _, _, frame in selected))
    for group, (label, rank, pair, frame) in enumerate(selected):
        x0 = 0.038 + group * 0.324
        block_width = 0.30
        figure.text(x0, 0.756, f"{label}  ·  {rank + 1} of {len(ranking)}", size=10.8,
                    weight="bold", color=MUTED)
        figure.text(x0, 0.700, f"{pair.target_a} + {pair.target_b}", size=15, weight="bold", color=navy)
        figure.text(x0, 0.649, f"Pair error {pair.standardized_mae:.3f}  ·  {int(frame['n_cells'].iloc[0]):,} cells",
                    size=10.2, color=MUTED)
        columns = [x0, x0 + 0.151, x0 + 0.205]
        for xpos, heading in zip(columns, ["Program", "Sum", "Observed"], strict=True):
            figure.text(xpos, 0.564, heading, va="center", ha="left" if heading == "Program" else "right",
                        weight="bold", color=MUTED, size=9.3)
        axis = figure.add_axes((x0 + 0.222, 0.267, block_width - 0.222, 0.256))
        axis.barh(np.arange(len(frame)), frame["residual"], color=[PANEL_COLORS[p] for p in panel_ids], height=.46)
        axis.axvline(0, color=MUTED, lw=0.8)
        axis.set(xlim=(-bound, bound), ylim=(len(frame) - 0.5, -0.5))
        axis.set_yticks([])
        axis.set_xticks([-bound / 1.08, 0, bound / 1.08],
                        labels=[f"−{bound / 1.08:.1f}", "0", f"{bound / 1.08:.1f}"], size=8)
        axis.set_title("Residual", fontsize=9.3, weight="bold", color=MUTED, pad=12)
        axis.spines["left"].set_visible(False)
        for pos, row in enumerate(frame.itertuples()):
            y = 0.523 - ((pos + .5) / len(frame)) * .256
            figure.text(columns[0], y, PANEL_LABELS[row.Index], va="center", size=9.7, color=INK)
            figure.text(columns[1], y, f"{row.additive_score:+.3f}", ha="right", va="center", size=9.5)
            figure.text(columns[2], y, f"{row.observed_shift:+.3f}", ha="right", va="center", size=9.5)
        if group:
            figure.add_artist(Rectangle((x0 - 0.012, 0.224), 0.00075, 0.55,
                                        transform=figure.transFigure, facecolor=FAINT, edgecolor="none"))
    figure.text(0.040, 0.136, "Sum = the two measured parent responses added. Residual = observed double minus sum. "
                "Scores and bars are in native log₂ units, with a common residual axis.", size=10.2, color=MUTED)
    figure.text(0.040, 0.077, "The pairs were chosen after measuring the errors. Ranking uses the mean of the four "
                "absolute residuals divided by their program-specific scales.", size=10.2, color=MUTED)
    return figure
