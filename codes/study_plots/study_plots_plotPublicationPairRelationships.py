from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from .ensemble_display import PRIMARY_PROGRAMS


def plot_publication_pair_relationships(root: Path) -> Figure:
    """Compare the six pair-level correlations and count the glycolytic and erythroid rank combinations."""
    directory = Path(root) / "results/v1_test"
    scored = pd.read_csv(directory / "predictions-and-outcomes.csv")
    edges = pd.read_csv(directory / "program-relationships.csv")
    sources = ("observed_shift", "repeatability_blend")
    edges = edges.pivot(index=["program_a", "program_b"], columns="source", values="spearman_rho")
    labels = dict(zip(PRIMARY_PROGRAMS, ("G1/S", "MHC-I", "Glycolytic", "Erythroid")))
    pair = ("glycolytic_enzymes", "erythroid_output")
    figure = Figure(figsize=(9.5, 4.7), facecolor="white")
    ink, muted = "#19364C", "#486070"
    figure.text(.045, .90, "Pair forecasts weakened the glycolytic–erythroid relationship",
                weight="bold", size=15.5, color=ink)
    figure.text(.045, .825, "27 held-out double activations   ·   Each pair contributes one shift per program",
                size=10.3, color=muted)
    figure.text(.045, .72, "A    Where did the pairs rank?", weight="bold", size=12, color=ink)
    figure.text(.535, .72, "B    All six program correlations", weight="bold", size=12, color=ink)
    cmap = LinearSegmentedColormap.from_list("pair_counts", ["#F3F8F6", "#8FD7C5", "#005C68"])
    for i, (source, name) in enumerate(zip(sources, ("Measured RNA", "Penalized forecast"))):
        frame = scored.pivot(index=["target_a", "target_b"], columns="panel_id", values=source)
        if len(frame) != 27 or frame.loc[:, list(pair)].nunique().min() != len(frame):
            raise ValueError("Expected 27 distinct ranks for each glycolytic and erythroid response.")
        rank = frame[list(pair)].rank()
        rho = rank.corr().iloc[0, 1]
        if not np.isclose(rho, edges.loc[pair, source]):
            raise ValueError("Rank correlation differs from the released test table.")
        terciles = ((rank.astype(int) - 1) // 9).to_numpy()
        counts = np.zeros((3, 3), dtype=int)
        np.add.at(counts, (terciles[:, 1], terciles[:, 0]), 1)
        axis = figure.add_axes((.099 + .216 * i, .275, .175, .356))
        for y, x in np.ndindex(counts.shape):
            value = counts[y, x]
            axis.add_patch(Rectangle((x, y), 1, 1, facecolor=cmap(value / 9), edgecolor="white", lw=1.4))
            axis.text(x + .5, y + .5, str(value), ha="center", va="center",
                      weight="bold", fontsize=12, color="white" if value >= 7 else ink)
        axis.set(xlim=(0, 3), ylim=(0, 3), aspect="equal")
        axis.set_xticks(np.arange(3) + .5, ("Low", "Mid", "High"), fontsize=9)
        axis.set_yticks(np.arange(3) + .5, ("Low", "Mid", "High") if i == 0 else ("", "", ""), fontsize=9)
        axis.tick_params(length=0, pad=2, colors=muted)
        axis.spines[:].set_visible(False)
        axis.set_title(name, fontsize=10, color=ink, weight="bold", pad=5)
        if i == 0:
            axis.set_ylabel("Erythroid rank", size=9.5, color=ink)
    figure.text(.295, .175, "Glycolytic rank", size=9.5, ha="center", color=ink)
    left, rna_x, forecast_x = .535, .823, .949
    figure.text(rna_x, .624, "RNA ρ", size=9.7, color="#006B6E", ha="right", weight="bold")
    figure.text(forecast_x, .624, "Forecast ρ", size=9.7, color="#83428F", ha="right", weight="bold")
    ordered = [(a, b) for i, a in enumerate(PRIMARY_PROGRAMS) for b in PRIMARY_PROGRAMS[i + 1:]]
    for n, key in enumerate(ordered):
        y = .563 - .069 * n
        if key == pair:
            figure.add_artist(Rectangle((left - .008, y - .023), .429, .057, transform=figure.transFigure,
                                        facecolor="#F0F4DC", edgecolor="none", zorder=0))
        figure.text(left, y, f"{labels[key[0]]} / {labels[key[1]]}", size=10, color=ink, va="center")
        for source, x in zip(sources, (rna_x, forecast_x)):
            figure.text(x, y, f"{edges.loc[key, source]:+.3f}".replace("-", "−"), size=10, ha="right",
                        va="center", color=ink, weight="bold" if key == pair else "normal")
    figure.text(.045, .065, "Tile labels count pairs. Each rank third contains nine pairs per axis, ranked separately "
                "for RNA and the forecast.", size=9, color=muted)
    return figure
