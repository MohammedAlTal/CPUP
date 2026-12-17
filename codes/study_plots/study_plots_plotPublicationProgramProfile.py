from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, PercentFormatter

from .publication_network_style import GRID, INK, MUTED, NODES, PANEL_LABELS, SERIES


def plot_publication_program_profile(root: Path, panel_id: str) -> Figure:
    """Show named target contrasts, all three partner correlations and the held-out error distribution."""
    source = Path(root) / "results/scgpt"
    shifts = pd.read_csv(source / "target-shifts.csv")
    shifts = shifts.loc[shifts["panel_id"].eq(panel_id)].sort_values(["measured_shift", "target"])
    edges = pd.read_csv(source / "program-relationships.csv")
    metrics = pd.read_csv(source / "program-metrics.csv")
    metrics = metrics.loc[metrics["panel_id"].eq(panel_id)].set_index("model")
    if panel_id not in NODES or shifts.empty or shifts["target"].duplicated().any():
        raise ValueError("Supply a frozen program with one shift per target.")
    n = len(shifts)
    if not metrics["n_targets"].eq(n).all():
        raise ValueError("Readout metrics must use the same targets as the shifts.")
    selected = shifts.iloc[np.rint(np.linspace(0, n - 1, 5)).astype(int)]
    figure = Figure(figsize=(9.7, 6.4), facecolor="white")
    figure.text(.04, .938, PANEL_LABELS[panel_id], size=22, weight="bold", color=INK)
    figure.text(.04, .875, f"Observed and decoded program shifts across {n} held-out single-gene activations",
                color=MUTED, size=11.5)
    handles = [Patch(facecolor=color, label=label) for label, color in SERIES.values()]
    figure.legend(handles=handles, loc="lower left", bbox_to_anchor=(.037, .798), ncols=3,
                  fontsize=10.4, frameon=False, borderaxespad=0, handlelength=1.05,
                  columnspacing=1.85, handletextpad=.45)

    figure.text(.04, .742, "A   Target responses", size=13.3, weight="bold", color=INK)
    figure.text(.04, .701, "Five targets at the minimum, quartiles and maximum RNA shift.",
                size=9.1, color=MUTED)
    axis = figure.add_axes((.128, .175, .373, .49))
    targets_y = np.arange(len(selected))
    for j, (key, (_, color)) in enumerate(SERIES.items()):
        bars = axis.barh(targets_y + (j - 1) * .20, selected[f"{key}_shift"], height=.175,
                         color=color, zorder=3)
        for bar, value in zip(bars, selected[f"{key}_shift"]):
            digits = 4 if 0 < abs(value) < .0005 else 3
            axis.annotate(f"{value:+.{digits}f}".replace("-", "−"), (value, bar.get_y() + bar.get_height() / 2),
                          xytext=(3 if value >= 0 else -3, 0), textcoords="offset points",
                          ha="left" if value >= 0 else "right", va="center", size=8.6, color=INK)
    values = selected[[f"{k}_shift" for k in SERIES]].to_numpy()
    low, high = min(0., values.min()), max(0., values.max())
    span = max(high - low, np.finfo(float).eps)
    axis.set_xlim(low - .235 * span, high + .235 * span)
    axis.set_ylim(len(selected) - .56, -.56)
    axis.set_yticks(targets_y, selected["target"], size=9.6)
    axis.tick_params(axis="y", length=0, pad=4)
    axis.tick_params(axis="x", labelsize=9, length=3, color=MUTED)
    axis.xaxis.set_major_locator(MaxNLocator(nbins=4))
    axis.set_xlabel("Lane-matched shift (UCell units)", fontsize=10, color=INK)
    axis.axvline(0, lw=.9, color=MUTED, zorder=2)
    axis.grid(axis="x", color=GRID, linewidth=.65, zorder=0)
    axis.spines[["right", "left", "top"]].set_visible(False)
    axis.spines["bottom"].set_color(GRID)

    figure.text(.562, .742, "B   Co-response with other programs", size=13.3, weight="bold", color=INK)
    figure.text(.562, .701, "Spearman ρ across activation targets", size=9.6, color=MUTED)
    matrix = figure.add_axes((.745, .476, .209, .150))
    partners = [partner for partner in NODES if partner != panel_id]
    incident = edges.loc[edges["program_a"].eq(panel_id) | edges["program_b"].eq(panel_id)].copy()
    incident["partner"] = np.where(incident["program_a"].eq(panel_id), incident["program_b"], incident["program_a"])
    partner_values = incident.set_index("partner").loc[partners, [f"{key}_rho" for key in SERIES]].to_numpy()
    cmap = LinearSegmentedColormap.from_list("co_response", ["#A54225", "#FCFAF5", "#19767E"])
    matrix.imshow(partner_values, cmap=cmap, vmin=-1, vmax=1, aspect="auto")
    matrix.set_xticks(range(len(SERIES)), [label for label, _ in SERIES.values()], fontsize=9.5)
    matrix.xaxis.tick_top()
    matrix.set_yticks(range(len(partners)), [PANEL_LABELS[k] for k in partners], fontsize=9.1)
    matrix.tick_params(axis="both", which="both", length=0, pad=4)
    matrix.spines[:].set_visible(False)
    for (i, j), value in np.ndenumerate(partner_values):
        matrix.text(j, i, f"{value:+.3f}".replace("-", "−"), ha="center", va="center", size=9.2,
                    weight="bold", color="white" if abs(value) > .78 else INK)
    matrix.set_xticks([.5, 1.5], minor=True)
    matrix.set_yticks([.5, 1.5], minor=True)
    matrix.grid(which="minor", color="white", linewidth=2)

    figure.text(.562, .397, "C   Prediction error across all targets", size=13.3, weight="bold", color=INK)
    errors = figure.add_axes((.622, .172, .326, .167))
    largest_error = shifts[["pca_absolute_error", "scgpt_absolute_error"]].to_numpy().max()
    for key, linestyle in (("pca", "-"), ("scgpt", (0, (4, 2)))):
        error = np.sort(shifts[f"{key}_absolute_error"])
        errors.step(np.r_[0., error, largest_error], np.r_[np.arange(n + 1) / n, 1.], where="post", linewidth=2,
                    color=SERIES[key][1], linestyle=linestyle,
                    label=SERIES[key][0])
    errors.legend(loc="lower right", bbox_to_anchor=(1.02, 1.025), ncols=2, frameon=False,
                  borderaxespad=0, fontsize=8.6, handlelength=2, handletextpad=.45, columnspacing=1.4)
    errors.set_xlim(left=0)
    errors.set_ylim(0, 1.025)
    errors.set_yticks([0, .5, 1])
    errors.yaxis.set_major_formatter(PercentFormatter(xmax=1., decimals=0))
    errors.xaxis.set_major_locator(MaxNLocator(nbins=4))
    errors.tick_params(axis="both", labelsize=8.6, length=2.5, color=MUTED)
    errors.set_xlabel("Absolute shift error (UCell units)", fontsize=9.5, color=INK)
    errors.set_ylabel("Targets ≤ error", fontsize=9.5, color=INK, labelpad=2)
    errors.grid(axis="y", linewidth=.65, color=GRID)
    errors.set_axisbelow(True)
    errors.spines[["top", "right"]].set_visible(False)
    errors.spines[["bottom", "left"]].set_color(GRID)
    figure.text(.04, .036, "Target rank agreement with RNA", size=9.5, weight="bold", color=INK)
    figure.text(.302, .036, f"PCA  ρ = {metrics.at['pca', 'shift_spearman']:.3f}", size=9.5, color=SERIES["pca"][1])
    figure.text(.473, .036, f"scGPT  ρ = {metrics.at['scgpt', 'shift_spearman']:.3f}", size=9.5, color=SERIES["scgpt"][1])
    figure.text(.680, .036, f"RNA halves  ρ = {metrics.at['pca', 'split_half_spearman']:.3f}", size=9.5, color=MUTED)
    return figure
