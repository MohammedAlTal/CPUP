import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import MaxNLocator

from .response_figure_style import FAINT, INK, MUTED, PANEL_LABELS


def plot_development_ridge_metrics(program_metrics: pd.DataFrame) -> Figure:
    """Show each program’s labeled out-of-fold errors and count the pairs that ridge predicted more closely."""
    overall = program_metrics.loc[program_metrics["scope"].eq("overall")].iloc[0]
    programs = program_metrics.loc[program_metrics["scope"].eq("program")].set_index("panel_id")
    ids = [p for p in PANEL_LABELS if p in programs.index]
    programs = programs.loc[ids]
    figure = Figure(figsize=(13.4, 6.4))
    navy, addition, ridge = "#194f70", "#8999a2", "#00766c"
    figure.add_artist(Rectangle((.038, .841), .006, .108, transform=figure.transFigure, color=navy, lw=0))
    figure.text(.055, .905, "Can ridge improve on the sum of the single responses?",
                color=navy, weight="bold", size=21)
    figure.text(.055, .85, f"Five-fold development predictions   ·   {int(overall.n_pairs)} pairs   ·   "
                f"Mean standardized error   {overall.addition_standardized_mae:.3f} addition    /    "
                f"{overall.ridge_standardized_mae:.3f} ridge", color=MUTED, size=11.5)
    figure.text(.18, .747, "Mean standardized absolute error", size=13, weight="bold", color=INK)
    figure.legend(handles=[Patch(facecolor=addition, label="Addition"), Patch(facecolor=ridge, label="Ridge")],
                  loc="center left", bbox_to_anchor=(.177, .697), frameon=False, ncols=2,
                  handlelength=1.2, handletextpad=.4, borderaxespad=0, columnspacing=1.3)
    height, bottom = .398, .234
    axis = figure.add_axes((.18, bottom, .373, height))
    positions = np.arange(len(programs))
    upper = max(programs[["addition_standardized_mae", "ridge_standardized_mae"]].max().max(), .05)
    for field, offset, color in [("addition_standardized_mae", -.16, addition),
                                 ("ridge_standardized_mae", .16, ridge)]:
        values = programs[field].to_numpy()
        bars = axis.barh(positions + offset, values, color=color, height=.265)
        axis.bar_label(bars, fmt="%.3f", padding=4, color=INK, size=9.8)
    axis.set(xlim=(0, upper * 1.22), ylim=(len(programs) - .5, -.5))
    axis.set_yticks(positions, [PANEL_LABELS[p] for p in ids], size=11)
    axis.tick_params(axis="y", length=0, pad=8)
    axis.grid(axis="x", color=FAINT, lw=.8)
    axis.set_axisbelow(True)
    axis.spines["left"].set_visible(False)
    axis.xaxis.set_major_locator(MaxNLocator(5))
    axis.set_xlabel("Mean absolute error / program scale", size=10.5)

    figure.text(.604, .747, "Native error (log₂)", size=13, weight="bold", color=INK)
    figure.text(.882, .747, "Pairs improved", size=13, ha="center", weight="bold", color=INK)
    figure.text(.65, .691, "Addition", color=MUTED, ha="center", weight="bold", size=10)
    figure.text(.74, .691, "Ridge", color=ridge, ha="center", weight="bold", size=10)
    figure.text(.882, .691, "Ridge error < addition error", color=MUTED, ha="center", size=9.3)
    for row_num, row in enumerate(programs.itertuples()):
        y = bottom + height * (1 - (row_num + .5) / len(programs))
        figure.text(.65, y, f"{row.addition_mae_log2:.3f}", ha="center", va="center", size=12)
        figure.text(.74, y, f"{row.ridge_mae_log2:.3f}", ha="center", va="center", size=12)
        figure.text(.882, y, f"{row.n_ridge_better} / {row.n_pairs}", ha="center", va="center", size=12)
    figure.text(.055, .069, f"Ridge reduced the four-program average error for {int(overall.n_ridge_better)} "
                f"of {int(overall.n_pairs)} pairs. Each pair was evaluated in its held-out fold.",
                color=MUTED, size=10.5)
    return figure
