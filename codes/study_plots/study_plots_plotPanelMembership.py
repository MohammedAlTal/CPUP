import networkx as nx
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.patches import FancyBboxPatch, Rectangle

from .response_figure_style import INK, MUTED, PANEL_COLORS, PANEL_LABELS


def plot_panel_membership(panels: dict) -> Figure:
    """Draw the approved program-to-marker links and list each marker's numerical score weight."""
    primary = [panel for panel in panels["panels"] if panel["role"] == "primary"]
    navy = "#195477"
    edge_color = "#54778b"
    figure = Figure(figsize=(16.2, 8.5), facecolor="white")
    figure.add_artist(Rectangle((0.034, 0.861), 0.006, 0.097, transform=figure.transFigure,
                                facecolor=navy, edgecolor="none"))
    figure.text(0.054, 0.928, "Primary K562 program panels", color=navy, weight="bold", fontsize=28,
                va="center")
    marker_count = len({marker for panel in primary for marker in panel["markers"]})
    figure.text(0.055, 0.876, f"{len(primary)} RNA panels  ·  {marker_count} measured transcripts  ·  "
                "Equal marker weights within each panel", fontsize=14, color=MUTED, va="center")

    slots = [(0.021, 0.486), (0.362, 0.486), (0.021, 0.081), (0.362, 0.081)]
    for panel, (left, bottom) in zip(primary, slots, strict=True):
        panel_id = panel["id"]
        markers = panel["markers"]
        color = PANEL_COLORS[panel_id]
        outline = tuple(0.65 * channel for channel in to_rgb(color))
        axis = figure.add_axes([left, bottom, 0.34, 0.335])
        graph = nx.Graph()
        graph.add_edges_from((panel_id, marker) for marker in markers)
        positions = {panel_id: (0., 0.)}
        left_count = len(markers) // 2
        for direction, genes in [(-1, markers[:left_count]), (1, markers[left_count:])]:
            height = 0.99 if len(genes) > 2 else 0.65
            for gene, y in zip(genes, np.linspace(height, -height, len(genes)), strict=True):
                positions[gene] = (direction * 1.07, y)

        nx.draw_networkx_edges(graph, positions, ax=axis, width=2.5, edge_color=edge_color)
        nx.draw_networkx_nodes(graph, positions, ax=axis, nodelist=[panel_id], node_size=1600,
                               node_color=color, edgecolors=outline, linewidths=2.7)
        nx.draw_networkx_nodes(graph, positions, ax=axis, nodelist=markers, node_size=235,
                               node_color=color, edgecolors=outline, linewidths=1.65)
        for gene in markers:
            x, y = positions[gene]
            side = -1 if x < 0 else 1
            axis.annotate(gene, (x, y), xytext=(side * 11, 0), textcoords="offset points",
                          ha="right" if side < 0 else "left", va="center", fontsize=12.4,
                          weight="semibold", color=INK)
        label_offset = -36 if len(markers) > 4 else -27
        axis.annotate(PANEL_LABELS[panel_id].replace(" ", "\n", 1), (0, 0),
                      xytext=(0, label_offset), textcoords="offset points", ha="center", va="top",
                      fontsize=13.2, linespacing=1.05, weight="bold", color=INK,
                      bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.1})
        axis.set(xlim=(-2.42, 2.42), ylim=(-1.27, 1.27))
        axis.set_axis_off()

    key = figure.add_axes([0.734, 0.076, 0.239, 0.739])
    key.set(xlim=(0, 1), ylim=(0, 1))
    key.set_axis_off()
    border = FancyBboxPatch((0.012, 0.013), 0.976, 0.974, boxstyle="round,pad=0.010,rounding_size=0.023",
                            facecolor="white", edgecolor=navy, linewidth=1.8, clip_on=False)
    key.add_patch(border)
    key.text(0.073, 0.915, "Reading the network", color=navy, fontsize=17.5, weight="bold")
    key.scatter([0.115], [0.816], s=500, c=navy, edgecolors="#163e55", linewidths=1.5)
    key.text(0.206, 0.816, "Program score", va="center", fontsize=12.8, color=INK)
    key.scatter([0.115], [0.729], s=125, c=navy, edgecolors="#163e55", linewidths=1.2)
    key.text(0.206, 0.729, "Measured transcript", va="center", fontsize=12.8, color=INK)
    key.plot([0.065, 0.166], [0.642, 0.642], lw=2.5, color=edge_color)
    key.text(0.206, 0.642, "Membership in the panel", va="center", fontsize=12.8, color=INK)
    key.plot([0.073, 0.92], [0.564, 0.564], lw=0.8, color="#cbd8de")
    key.text(0.073, 0.497, "Weight per transcript", color=navy, fontsize=14.2, weight="bold")
    for index, panel in enumerate(primary):
        y = 0.423 - 0.074 * index
        panel_id = panel["id"]
        key.add_patch(Rectangle((0.075, y - 0.014), 0.019, 0.028, color=PANEL_COLORS[panel_id]))
        key.text(0.122, y, PANEL_LABELS[panel_id], va="center", fontsize=12.1, color=INK)
        key.text(0.918, y, f"1/{len(panel['markers'])}", ha="right", va="center",
                 fontsize=12.6, weight="semibold", color=INK)
    key.text(0.073, 0.085, "Each panel averages its markers’\nlog₂ expression shifts.",
             va="center", fontsize=11.1, linespacing=1.35, color=MUTED)
    return figure
