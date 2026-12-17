from itertools import combinations

from matplotlib.lines import Line2D

from .ensemble_display import PRIMARY_PROGRAMS


NODES = {
    "g1s_replication": (.5, .84, "G1/S", "G1/S replication", "#CBE3FF", "#165CA4"),
    "mhci_loading": (.105, .125, "MHC-I", "MHC-I loading", "#B6EDDB", "#006646"),
    "glycolytic_enzymes": (.5, .358, "GLY", "Glycolytic enzymes", "#FFE4A6", "#8C5000"),
    "erythroid_output": (.895, .125, "ERY", "Erythroid output", "#F5D1EF", "#8E2874"),
}
POSITIVE = "#087D91"
NEGATIVE = "#C64C24"
LINE_BASE = .85
LINE_SCALE = 11.0


def plot_graph_network(axis, correlations, background):
    """Draw a planar four-program network with identical node positions and signed edge scales."""
    axis.set(xlim=(0, 1), ylim=(0, 1))
    axis.set_axis_off()
    for (a, b), rho in zip(combinations(PRIMARY_PROGRAMS, 2), correlations, strict=True):
        x1, y1 = NODES[a][:2]
        x2, y2 = NODES[b][:2]
        color = POSITIVE if rho >= 0 else NEGATIVE
        width = LINE_BASE + LINE_SCALE * abs(rho)
        axis.add_line(Line2D([x1, x2], [y1, y2], lw=width, color=color,
                             solid_capstyle="round", alpha=.87, zorder=1))
        axis.text((x1 + x2) / 2, (y1 + y2) / 2, f"{rho:+.3f}".replace("-", "−"),
                  ha="center", va="center", color=color, weight="bold", size=10.4, zorder=2,
                  bbox={"boxstyle": "round,pad=.15", "facecolor": background, "edgecolor": "none"})
    for x, y, short, _, fill, outline in NODES.values():
        axis.plot(x, y, "o", ms=40, mfc=fill, mec=outline, mew=1.8, zorder=3)
        axis.text(x, y, short, ha="center", va="center", size=9.4, weight="bold", color=outline, zorder=4)
