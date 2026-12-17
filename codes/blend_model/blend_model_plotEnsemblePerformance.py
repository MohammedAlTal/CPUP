import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .ensemble_display import MODEL_LABELS, PRIMARY_PROGRAMS
from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_ensemble_performance(model_metrics: pd.DataFrame, cohort_label: str) -> Figure:
    """Rank every model by error and compare the two program-specific blends for each readout."""
    overall = model_metrics.loc[model_metrics["panel_id"].eq("all_primary")].sort_values(["rank", "model"])
    by_program = model_metrics.pivot(index="panel_id", columns="model", values="standardized_mae")
    navy, teal, slate = "#194f70", "#00766c", "#7a8e99"
    figure = Figure(figsize=(14.0, 6.7))
    figure.add_artist(Rectangle((.035, .842), .005, .104, transform=figure.transFigure, color=navy, lw=0))
    figure.text(.052, .905, "Does penalizing unstable forecasts improve prediction?",
                color=navy, weight="bold", size=20)
    figure.text(.052, .848, f"{cohort_label}   ·   {int(overall['n_pairs'].iloc[0])} double activations   ·   "
                "Mean standardized absolute error", color=MUTED, size=11.5)
    figure.text(.18, .754, "Error across four programs", size=13.5, color=INK, weight="bold")
    axis = figure.add_axes((.18, .219, .298, .473))
    colors = [teal if m == "repeatability_blend" else navy if m == "program_blend" else slate for m in overall["model"]]
    bars = axis.barh(np.arange(len(overall)), overall["standardized_mae"], height=.64, color=colors)
    axis.bar_label(bars, fmt="%.4f", padding=4, fontsize=9.7, color=INK)
    axis.set_yticks(np.arange(len(overall)), [MODEL_LABELS[m] for m in overall["model"]], fontsize=10.7)
    axis.set_xlim(0, max(.05, overall["standardized_mae"].max()) * 1.23)
    axis.set_ylim(len(overall) - .5, -.5)
    axis.tick_params(axis="y", length=0, pad=6)
    axis.grid(axis="x", color=FAINT, linewidth=.7)
    axis.set_axisbelow(True)
    axis.spines["left"].set_visible(False)
    axis.set_xlabel("Mean absolute error / program scale", fontsize=10, labelpad=6)

    figure.text(.536, .754, "Effect of the repeatability penalty", size=13.5, color=INK, weight="bold")
    cells = [(.736, "Penalty off"), (.824, "Penalty on"), (.915, "Gain")]
    for x, name in cells:
        figure.text(x, .667, name, ha="center", color=teal if name == "Penalty on" else MUTED, weight="bold", size=10.3)
    for i, program in enumerate(PRIMARY_PROGRAMS):
        y = .573 - .090 * i
        off, on = by_program.loc[program, ["program_blend", "repeatability_blend"]]
        figure.text(.536, y, PANEL_LABELS[program], va="center", size=11.0, color=INK)
        for x, value in [(cells[0][0], f"{off:.4f}"), (cells[1][0], f"{on:.4f}"), (cells[2][0], f"{off - on:+.4f}")]:
            figure.text(x, y, value, ha="center", va="center", size=10.8, color=INK)
    figure.text(.052, .071, "Shorter bars indicate closer predictions. Gain is the error with the penalty off "
                "minus the error with it on. Positive values favor the penalty.",
                size=10.2, color=MUTED)
    return figure
