import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import MaxNLocator

from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_development_ridge_example(predictions: pd.DataFrame) -> Figure:
    """Compare the held-out ridge correction with the measured departure from addition for DUSP9 + SNAI1."""
    rows = predictions.loc[predictions["target_a"].eq("DUSP9") & predictions["target_b"].eq("SNAI1")]
    if rows.empty:
        raise ValueError("The labeled example requires the DUSP9 + SNAI1 development predictions.")
    rows = rows.set_index("panel_id")
    rows = rows.loc[[p for p in PANEL_LABELS if p in rows.index]]
    fold = int(rows["development_fold"].iloc[0])
    training = predictions.loc[predictions["development_fold"].ne(fold), ["target_a", "target_b"]]
    figure = Figure(figsize=(13.4, 6.4))
    navy, observed, ridge = "#194f70", "#596d79", "#00766c"
    figure.add_artist(Rectangle((.038, .841), .006, .108, transform=figure.transFigure, color=navy, lw=0))
    figure.text(.055, .905, "DUSP9 + SNAI1   |   How much of the departure did ridge predict?",
                color=navy, weight="bold", size=20)
    figure.text(.055, .85, f"Held-out fold {fold}   ·   {int(rows['n_cells'].iloc[0])} measured cells   ·   "
                f"Ridge trained on the other {len(training.drop_duplicates())} development pairs",
                color=MUTED, size=11.5)
    figure.text(.177, .747, "Departure from addition (log₂ shift)", size=13, weight="bold", color=INK)
    figure.legend(handles=[Patch(facecolor=observed, label="Observed − addition"),
                           Patch(facecolor=ridge, label="Ridge − addition")], loc="center left",
                  bbox_to_anchor=(.174, .693), frameon=False, ncols=2, handlelength=1.2,
                  handletextpad=.45, borderaxespad=0, columnspacing=1.4)
    height, bottom = .397, .235
    axis = figure.add_axes((.177, bottom, .418, height))
    positions = np.arange(len(rows))
    shifts = rows[["ridge_correction", "observed_residual"]].to_numpy()
    low, high = min(0, shifts.min()), max(0, shifts.max())
    margin = .16 * max(high - low, .05)
    for field, offset, color in [("observed_residual", -.16, observed), ("ridge_correction", .16, ridge)]:
        bars = axis.barh(positions + offset, rows[field], color=color, height=.265)
        axis.bar_label(bars, fmt="%+.3f", padding=4, color=INK, size=9.8)
    axis.set(xlim=(low - margin, high + margin), ylim=(len(rows) - .5, -.5))
    axis.set_yticks(positions, [PANEL_LABELS[p] for p in rows.index], size=11)
    axis.tick_params(axis="y", length=0, pad=8)
    axis.axvline(0, color=MUTED, lw=.8)
    axis.grid(axis="x", color=FAINT, lw=.8)
    axis.set_axisbelow(True)
    axis.spines["left"].set_visible(False)
    axis.xaxis.set_major_locator(MaxNLocator(6))
    axis.set_xlabel("Shift relative to the sum of the parent singles", size=10.5)

    figure.text(.661, .747, "Program shift (log₂)", size=13, weight="bold", color=INK)
    for x, name, color in [(.68, "Addition", MUTED), (.788, "Ridge", ridge), (.895, "Observed", observed)]:
        figure.text(x, .691, name, ha="center", color=color, size=10.2, weight="bold")
    for i, row in enumerate(rows.itertuples()):
        y = bottom + height * (1 - (i + .5) / len(rows))
        for x, value in [(.68, row.additive_score), (.788, row.ridge_score), (.895, row.observed_shift)]:
            figure.text(x, y, f"{value:+.3f}", va="center", ha="center", size=12)
    figure.text(.055, .069, "This pair was selected for its large additive error in the preceding development "
                "analysis. Across-pair performance is reported separately.", color=MUTED, size=10.1)
    return figure
