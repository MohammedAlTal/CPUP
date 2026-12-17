from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .publication_network_style import GRID, INK, MUTED, NEGATIVE, NODES, POSITIVE, SERIES


def plot_publication_program_networks(root: Path) -> Figure:
    """Draw all six RNA and readout correlations with shared node positions and edge scales."""
    edges = pd.read_csv(Path(root) / "results/scgpt/program-relationships.csv")
    programs = list(NODES)
    pairs = list(combinations(programs, 2))
    edge_index = pd.MultiIndex.from_tuples(pairs, names=["program_a", "program_b"])
    edges = edges.set_index(["program_a", "program_b"]).loc[edge_index]
    n_targets, = edges["n_targets"].unique()
    figure = Figure(figsize=(9.7, 6.7), facecolor="white")
    figure.text(.04, .94, "Program co-response across single-gene activations", size=18,
                weight="bold", color=INK)
    figure.text(.04, .885, f"Each edge gives the Spearman correlation between two program shifts across {n_targets} targets.",
                size=10.8, color=MUTED)

    x = np.linspace(.067, .933, len(programs))
    heights = {(0, 2): .275, (0, 3): .56, (1, 3): -.34}
    row_centres = (.715, .462, .209)
    descriptions = {"measured": "Measured scores", "pca": "32 coordinates", "scgpt": "512 coordinates"}
    for (source, (name, color)), center in zip(SERIES.items(), row_centres):
        axis = figure.add_axes((.169, center - .10, .79, .22))
        axis.axis("off")
        axis.set(xlim=(0, 1), ylim=(-.415, .64))
        figure.text(.04, center + .004, name, color=color, size=16, weight="bold")
        figure.text(.04, center - .026, descriptions[source], color=MUTED, size=8.8)
        for left, right in combinations(range(len(programs)), 2):
            rho = edges.at[(programs[left], programs[right]), f"{source}_rho"]
            if not np.isfinite(rho):
                raise ValueError(f"Undefined correlation for {programs[left]}, {programs[right]}, {source}.")
            height = heights.get((left, right), 0.)
            t = np.linspace(0, 1, 120)
            edge_color = POSITIVE if rho >= 0 else NEGATIVE
            axis.plot(x[left] + (x[right] - x[left]) * t, 4 * height * t * (1 - t),
                      color=edge_color, linewidth=1.1 + 5 * abs(rho), solid_capstyle="round",
                      linestyle="-" if rho >= 0 else (0, (3, 1.5)), zorder=1)
            axis.text((x[left] + x[right]) / 2, height, f"{rho:+.3f}".replace("-", "−"),
                      va="center", ha="center", size=9.7, weight="bold", color=edge_color, zorder=3,
                      bbox={"facecolor": "white", "edgecolor": "none", "pad": .85})
        for pos, (label, fill, outline) in zip(x, NODES.values()):
            axis.text(pos, 0, label, ha="center", va="center", size=9.1, weight="bold",
                      linespacing=1.0, color=INK, zorder=4,
                      bbox={"boxstyle": "round,pad=.38", "facecolor": fill,
                            "edgecolor": outline, "linewidth": 1.25})
    for y in (.585, .332):
        figure.add_artist(Line2D([.04, .96], [y, y], transform=figure.transFigure,
                                 linewidth=.7, color=GRID))
    handles = [Line2D([], [], color=POSITIVE, lw=2.8, label="Positive correlation"),
               Line2D([], [], color=NEGATIVE, lw=2.8, linestyle=(0, (3, 1.5)), label="Negative correlation")]
    figure.legend(handles=handles, loc="lower left", bbox_to_anchor=(.037, .025), ncols=2,
                  fontsize=9.6, frameon=False, borderaxespad=0, handlelength=2.5, columnspacing=1.9)
    figure.text(.58, .041, "Thicker edges indicate larger |ρ|.", fontsize=9.6, color=MUTED)
    return figure
