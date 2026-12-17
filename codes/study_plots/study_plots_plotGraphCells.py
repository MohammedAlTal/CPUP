import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from .ensemble_display import PRIMARY_PROGRAMS
from .plot_graph_network import NODES
from .response_figure_style import FAINT, INK, MUTED


def plot_graph_cells(cells, panels, predictions):
    """Display sampled single-cell counts beside the full-cohort shifts for DUSP9 and SNAI1."""
    groups = ["S control", "DUSP9", "SNAI1", "D control", "DUSP9 + SNAI1"]
    genes = [g for key in PRIMARY_PROGRAMS for g in panels[key]]
    if (len(genes) != 21 or len(set(genes)) != 21 or cells.barcode.duplicated().any()
            or set(cells.group) != set(groups) or cells.groupby("group").size().min() < 96
            or not np.isfinite(cells[genes + ["library_umis"]]).all().all()
            or (cells[genes] < 0).any().any() or (cells.library_umis <= 0).any()):
        raise ValueError("Expected 21 markers and unique cells from five complete groups.")
    pair = predictions.loc[predictions.target_a.eq("DUSP9") & predictions.target_b.eq("SNAI1")]
    scores = pair.set_index("panel_id", verify_integrity=True).loc[list(PRIMARY_PROGRAMS)]
    fields = ["observed_shift", "addition", "graph"]
    if not np.isfinite(scores[fields]).all().all():
        raise ValueError("The DUSP9 + SNAI1 example requires four complete program comparisons.")
    rng = np.random.default_rng(4549)
    cmap = LinearSegmentedColormap.from_list("cell_rna", [
        (0, "#101F3C"), (.12, "#285382"), (.32, "#0AA4AC"), (.56, "#85DDD0"),
        (.77, "#FFDE79"), (1, "#F77245")])
    fig = Figure(figsize=(16.2, 9.55), facecolor="white")
    fig.text(.032, .934, "DUSP9 + SNAI1   /   A missed drop in G1/S RNA", size=21.5, color=INK, weight="bold")
    fig.text(.033, .884, "Norman K562   /   21 markers in four programs   /   96 sampled cells per group",
             size=11.7, color=MUTED)
    fig.text(.733, .949, "UMIs per 10,000   ·   log(1 + x) scale", size=10.3, color=INK, weight="bold")
    scale = fig.add_axes([.734, .910, .23, .021])
    scale.imshow(np.linspace(0, 1, 500)[None], aspect="auto", extent=(0, np.log1p(80), 0, 1), cmap=cmap)
    ticks = [0, 1, 3, 10, 30, 80]
    scale.set_xticks(np.log1p(ticks), ticks)
    scale.set_yticks([])
    scale.tick_params(length=0, pad=3, colors=MUTED, labelsize=9.3)
    scale.spines[:].set_visible(False)
    fig.add_artist(Line2D([.032, .968], [.85] * 2, color=FAINT, lw=1))

    top, bottom, left = .751, .155, .174
    row = (top - bottom) / len(genes)
    fig.text(.032, .785, "Program", weight="bold", size=11, color=INK)
    fig.text(.165, .785, "Gene", weight="bold", size=11, color=INK, ha="right")
    for i, group in enumerate(groups):
        x = left + .111 * i + (.007 if i >= 3 else 0)
        frame = cells.loc[cells.group.eq(group)].sort_values("barcode")
        sample = frame.iloc[rng.choice(len(frame), 96, replace=False)].sort_values(["library_umis", "barcode"])
        normalized = sample[genes].to_numpy() * 10000. / sample.library_umis.to_numpy()[:, None]
        axis = fig.add_axes([x, bottom, .106, top - bottom])
        axis.imshow(np.log1p(normalized.T), vmin=0, vmax=np.log1p(80), cmap=cmap,
                    interpolation="nearest", aspect="auto")
        axis.set_axis_off()
        fig.text(x + .053, .808, group, ha="center", size=10.9, weight="bold", color=INK)
        fig.text(x + .053, .776, f"{len(frame):,} total", ha="center", size=9.6, color=MUTED)
    column_x = [.783, .866, .939]
    fig.text(.861, .808, "Double response   ·   log₂ shift", ha="center", color=INK, weight="bold", size=11)
    for x, label in zip(column_x, ["Measured", "Addition", "Graph"]):
        fig.text(x, .776, label, ha="center", color=MUTED, size=9.8, weight="bold")
    start = 0
    labels = ["G1/S\nreplication", "MHC-I\nloading", "Glycolytic\nenzymes", "Erythroid\noutput"]
    for key, label in zip(PRIMARY_PROGRAMS, labels):
        fill, outline = NODES[key][-2:]
        height = row * len(panels[key])
        y = top - row * start
        if start:
            fig.add_artist(Line2D([.032, .968], [y] * 2, lw=3.7, color="white", zorder=6))
            fig.add_artist(Line2D([.747, .968], [y] * 2, lw=.7, color=FAINT, zorder=7))
        fig.add_artist(Rectangle((.031, y - height + .002), .004, height - .004,
                                 facecolor=outline, transform=fig.transFigure))
        fig.text(.044, y - height / 2, label, size=10.4, va="center", color=outline, weight="bold")
        for j, gene in enumerate(panels[key]):
            fig.text(.165, y - row * (j + .5), gene, va="center", ha="right", color=INK, size=9.35)
        for j, (x, field) in enumerate(zip(column_x, fields)):
            fig.text(x, y - height / 2, f"{scores.at[key, field]:+.3f}".replace("-", "−"),
                     weight="bold" if j == 0 else "normal", color=outline if j == 0 else INK,
                     va="center", ha="center", size=12.8,
                     bbox={"boxstyle": "round,pad=.27", "facecolor": fill, "edgecolor": "none"} if j == 0 else None)
        start += len(panels[key])
    fig.add_artist(Line2D([.032, .968], [.127] * 2, color=FAINT, lw=1))
    fig.text(.033, .088, "Each column is one sampled cell, ordered by increasing library size within each group. "
             "The S controls accompany single activations and the D controls accompany doubles.", color=INK, size=10.05)
    fig.text(.033, .047, "The shifts at right use all available cells and lane-matched controls. "
             "The graph forecast held out this pair. This example was selected after observing the large G1/S error.",
             color=MUTED, size=10.05)
    return fig
