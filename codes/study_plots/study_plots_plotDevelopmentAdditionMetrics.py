import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

from .response_figure_style import FAINT, INK, MUTED, PANEL_COLORS, PANEL_LABELS


def plot_development_addition_metrics(metrics: pd.DataFrame) -> Figure:
    """Draw labeled mean absolute errors by program in native units and on the fixed single-response scales."""
    overall = metrics.loc[metrics["scope"].eq("overall")].iloc[0]
    programs = metrics.loc[metrics["scope"].eq("program")]
    ids = programs["panel_id"].tolist()
    row_index = np.arange(len(ids))
    colors = [PANEL_COLORS[p] for p in ids]
    figure = Figure(figsize=(12.8, 5.9))
    navy = "#194f70"
    figure.add_artist(Rectangle((0.035, 0.841), 0.006, 0.109, transform=figure.transFigure,
                                facecolor=navy, edgecolor="none"))
    figure.text(0.054, 0.906, "How closely does addition predict the measured doubles?",
                size=20.5, weight="bold", color=navy)
    figure.text(0.054, 0.851, f"{int(overall.n_pairs)} development pairs   ·   {len(ids)} primary K562 programs"
                f"   ·   Mean absolute error across programs and pairs = {overall.standardized_mae:.3f} standardized units",
                size=11.2, color=MUTED)
    for i, (field, title, xlabel) in enumerate([
        ("mae_log2", "Error on the measured RNA scale", "Mean absolute error (log₂ shift)"),
        ("standardized_mae", "Error relative to single responses", "Mean absolute error / program scale"),
    ]):
        x0 = 0.182 if i == 0 else 0.605
        axis = figure.add_axes((x0, 0.267, 0.331, 0.413))
        scores = programs[field].to_numpy()
        axis.barh(row_index, scores, color=colors, height=0.55)
        for y, value in zip(row_index, scores, strict=True):
            axis.annotate(f"{value:.3f}", xy=(value, y), xytext=(5, 0), textcoords="offset points",
                          va="center", size=10.5, color=INK, weight="semibold")
        axis.set_xlim(0, max(float(scores.max()) * 1.26, 0.06))
        axis.set_ylim(len(ids) - 0.4, -0.6)
        axis.set_yticks(row_index, labels=[PANEL_LABELS[p] for p in ids] if i == 0 else [""] * len(ids),
                        size=11)
        axis.tick_params(axis="y", length=0, pad=7)
        axis.spines["left"].set_visible(False)
        axis.grid(axis="x", color=FAINT, linewidth=0.8)
        axis.set_axisbelow(True)
        axis.xaxis.set_major_locator(MaxNLocator(5))
        axis.set_title(title, loc="left", size=13.5, color=INK, weight="bold", pad=11)
        axis.set_xlabel(xlabel, size=10.7, labelpad=5)
    figure.text(0.054, 0.124, "Addition predicts each double by summing its two measured single-gene program shifts. "
                "Smaller bars indicate closer agreement.", size=10.2, color=MUTED)
    figure.text(0.054, 0.071, "For the standardized error, divide each absolute error by its program’s "
                "single-target RMS scale. Each program and each pair receives equal weight.", size=10.2, color=MUTED)
    return figure
