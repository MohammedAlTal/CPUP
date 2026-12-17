import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

from .response_figure_style import FAINT, INK, MUTED


def plot_ensemble_pair_gains(pair_errors: pd.DataFrame, cohort_label: str) -> Figure:
    """Label every pair's change in mean standardized error under the penalized ensemble."""
    errors = pair_errors.pivot(index=["target_a", "target_b"], columns="model", values="standardized_mae")
    gains = errors[["addition", "program_blend"]].subtract(errors["repeatability_blend"], axis=0)
    gains = gains.sort_values("addition", ascending=False, kind="stable")
    n = len(gains)
    figure = Figure(figsize=(12.6, max(6.4, 3 + .25 * n)))
    navy = "#194f70"
    figure.add_artist(Rectangle((.035, .901), .005, .072, transform=figure.transFigure, color=navy, lw=0))
    figure.text(.052, .944, "Where did the penalized ensemble help?", color=navy, weight="bold", size=20)
    figure.text(.052, .902, f"{cohort_label}   ·   All {n} pairs   ·   Ordered by gain over addition",
                color=MUTED, size=10.8)
    for field, title, left in [("addition", "Gain over addition", .225),
                               ("program_blend", "Gain over the same blend without penalty", .612)]:
        axis = figure.add_axes((left, .121, .302, .699))
        vals = gains[field].to_numpy()
        limit = max(np.max(np.abs(vals)), .0001)
        axis.barh(np.arange(n), vals, height=.61, color=np.where(vals >= 0, "#00766c", "#a45b3b"))
        axis.set(xlim=(-limit * 1.07, limit * 1.07), ylim=(n - .5, -.5))
        axis.xaxis.set_major_locator(MaxNLocator(nbins=5, symmetric=True))
        axis.set_yticks(np.arange(n), [f"{a} + {b}" for a, b in gains.index] if field == "addition" else [""] * n,
                        fontsize=8.6)
        axis.tick_params(axis="y", length=0)
        axis.grid(axis="x", color=FAINT, linewidth=.65)
        axis.set_axisbelow(True)
        axis.axvline(0, color=MUTED, linewidth=.85)
        axis.spines["left"].set_visible(False)
        axis.set_title(title, fontsize=11.8, color=INK, pad=9)
        axis.set_xlabel("Difference in standardized error", fontsize=9.4)
    figure.text(.052, .031, "Positive values indicate lower error for the penalized ensemble. "
                "The panels use separate horizontal scales.", size=10, color=MUTED)
    return figure
