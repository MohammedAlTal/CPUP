import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator

from .response_figure_style import FAINT, INK, MUTED, PANEL_COLORS, PANEL_LABELS


def plot_split_half_repeatability(tables: dict[str, pd.DataFrame], panels: dict) -> Figure:
    """Label each panel's median and split range and compare two halves for alphabetically sampled targets."""
    metrics = tables["repeatability"].set_index("panel_id")
    primary = [p["id"] for p in panels["panels"] if p["role"] == "primary"]
    exploratory = [p["id"] for p in panels["panels"] if p["role"] == "exploratory"]
    order = metrics.loc[primary, "median_spearman"].sort_values(ascending=False).index.tolist() + exploratory
    weakest = metrics.loc[primary, "median_spearman"].idxmin()
    seed = 4500
    half_scores = tables["half_scores"]
    scores = half_scores.loc[half_scores["panel_id"].eq(weakest) & half_scores["seed"].eq(seed)].sort_values("target")
    positions = np.rint(np.linspace(0, len(scores) - 1, min(6, len(scores)))).astype(int)
    examples = scores.iloc[positions]
    by_seed = tables["repeatability_by_seed"].set_index(["panel_id", "seed"])
    split = by_seed.loc[(weakest, seed)]
    splits = int(metrics.loc[weakest, "n_splits"])

    figure = Figure(figsize=(15.8, 6.9))
    navy, half_b_color = "#175479", "#ad5528"
    figure.add_artist(Rectangle((0.032, 0.858), 0.005, 0.103, transform=figure.transFigure, color=navy))
    figure.text(0.049, 0.925, "Repeatability of single-activation responses",
                size=23, weight="bold", color=navy)
    figure.text(0.050, 0.865, "Each half uses its own cells and reference controls. "
                "A higher Spearman correlation means the two halves rank activations more similarly.", size=11.2, color=MUTED)

    figure.text(0.043, 0.765, "How consistently do the target rankings agree?", size=15.0, weight="bold", color=INK)
    figure.text(0.043, 0.713, f"Each row uses {int(split['n_targets'])} targets. The range spans all {splits} splits.",
                size=11.0, color=MUTED)
    figure.text(0.539, 0.765, f"{PANEL_LABELS[weakest]} across the two halves", size=15, weight="bold", color=INK)
    figure.text(0.539, 0.713, f"Lowest primary median. For split {seed}, ρ = {split['spearman']:.3f} "
                f"across all {int(split['n_targets'])} targets.", size=11.0, color=MUTED)
    figure.add_artist(Rectangle((0.516, 0.191), 0.0008, 0.590, transform=figure.transFigure, color=FAINT))

    medians = figure.add_axes([0.158, 0.250, 0.180, 0.355])
    y = np.arange(len(order))[::-1].astype(float)
    y[:len(primary)] += 0.42
    figure.text(0.158, 0.650, "Median correlation", size=10, color=MUTED, weight="bold")
    figure.text(0.371, 0.650, "Median", size=10, ha="center", color=MUTED, weight="bold")
    figure.text(0.450, 0.650, "Min–max", size=10, ha="center", color=MUTED, weight="bold")
    for pos, key in zip(y, order, strict=True):
        row = metrics.loc[key]
        medians.barh(pos, row["median_spearman"], height=0.49, color=PANEL_COLORS[key])
        medians.text(1.18, pos, f"{row['median_spearman']:.3f}", va="center", ha="center", size=11.2,
                     weight="bold", transform=medians.get_yaxis_transform())
        medians.text(1.62, pos, f"{row['min_spearman']:.3f}–{row['max_spearman']:.3f}",
                     va="center", ha="center", size=10.2, transform=medians.get_yaxis_transform())
    labels = [PANEL_LABELS[key] if key in primary else f"{PANEL_LABELS[key]}\n(exploratory)" for key in order]
    medians.set_yticks(y, labels=labels, fontsize=10.6)
    lower = -1 if metrics.loc[order, "min_spearman"].min() < 0 else 0
    medians.set(xlim=(lower, 1), ylim=(-0.58, y[0] + 0.64), xlabel="Median split-half Spearman ρ")
    medians.set_xticks(np.linspace(lower, 1, 5))
    if exploratory:
        medians.axhline((y[len(primary) - 1] + y[len(primary)]) / 2, lw=0.9, color=FAINT)

    halves = figure.add_axes([0.610, 0.250, 0.203, 0.355])
    y_target = np.arange(len(examples))[::-1]
    halves.barh(y_target + 0.17, examples["score_a"], height=0.27, color=navy)
    halves.barh(y_target - 0.17, examples["score_b"], height=0.27, color=half_b_color)
    figure.text(0.610, 0.650, "Mean marker shift", size=10, color=MUTED, weight="bold")
    for x, label, color in ((0.862, "Half A", navy), (0.938, "Half B", half_b_color)):
        figure.text(x, 0.650, label, size=10.5, weight="bold", color=color, ha="center")
    for pos, row in zip(y_target, examples.itertuples(), strict=True):
        halves.text(1.24, pos, f"{row.score_a:+.3f}".replace("-", "−"), size=11, color=navy, ha="center",
                    va="center", transform=halves.get_yaxis_transform())
        halves.text(1.62, pos, f"{row.score_b:+.3f}".replace("-", "−"), size=11, color=half_b_color, ha="center",
                    va="center", transform=halves.get_yaxis_transform())
    halves.set_yticks(y_target, labels=examples["target"].tolist(), fontsize=10.8)
    halves.set_ylim(-0.58, len(examples) - 1 + 0.64)
    halves.margins(x=0.09)
    halves.xaxis.set_major_locator(MaxNLocator(nbins=4))
    halves.axvline(0, color=MUTED, linewidth=0.9)
    halves.set_xlabel("Mean marker shift (log₂ units)")
    for ax in (medians, halves):
        ax.tick_params(axis="y", length=0, pad=7)
        ax.spines["left"].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=FAINT, linewidth=0.7)
        ax.xaxis.labelpad = 9

    ranks = ", ".join(str(rank) for rank in positions + 1)
    figure.text(0.043, 0.111, "The range describes cell sampling within the Norman K562 screen.",
                size=10.3, color=MUTED)
    figure.text(0.539, 0.111, f"Examples are evenly spaced in alphabetical order (ranks {ranks}).",
                size=10.3, color=MUTED)
    figure.text(0.539, 0.070, "Upper bars show half A. Lower bars show half B. Zero is the matched control level.",
                size=10.3, color=MUTED)
    return figure
