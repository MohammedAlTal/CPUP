import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.patches import FancyBboxPatch, Rectangle

from .response_figure_style import FAINT, INK, MUTED, PANEL_COLORS, PANEL_LABELS


def plot_program_co_response(correlations: pd.DataFrame, panels: dict, focal_id: str) -> Figure:
    """Draw each signed rank correlation between the focal program and a named primary peer."""
    primary = [p["id"] for p in panels["panels"] if p["role"] == "primary"]
    peers = [p for p in primary if p != focal_id]
    focal_role = next(p["role"] for p in panels["panels"] if p["id"] == focal_id)
    subset = correlations.loc[correlations["panel_a"].eq(focal_id) | correlations["panel_b"].eq(focal_id)].copy()
    subset["peer"] = np.where(subset["panel_a"].eq(focal_id), subset["panel_b"], subset["panel_a"])
    subset = subset.set_index("peer", verify_integrity=True).loc[peers]
    navy, positive, negative = "#195477", "#246c75", "#9a5136"
    title = f"{PANEL_LABELS[focal_id]} and other K562 programs"
    figure = Figure(figsize=(13.9, 6.7), facecolor="white")
    figure.add_artist(Rectangle((0.035, 0.845), 0.006, 0.111, transform=figure.transFigure,
                                facecolor=navy, edgecolor="none"))
    figure.text(0.052, 0.914, title, color=navy, size=22, weight="bold")
    n = int(subset["n_targets"].iloc[0])
    figure.text(0.052, 0.854, f"{focal_role.capitalize()} readout  ·  Spearman correlations across "
                f"the same {n} single-gene activations", size=12, color=MUTED)

    axis = figure.add_axes((0.065, 0.155, 0.546, 0.615))
    corners = [(0.12, 0.78), (0.88, 0.78), (0.12, 0.22), (0.88, 0.22)]
    positions = dict(zip(primary, corners, strict=True))
    if focal_role == "exploratory":
        positions[focal_id] = (0.5, 0.5)
    graph = nx.Graph()
    graph.add_edges_from((focal_id, peer) for peer in peers)
    for peer in peers:
        rho = subset.at[peer, "spearman"]
        if np.isfinite(rho):
            edge_color = positive if rho >= 0 else negative
            line_style = "solid" if rho >= 0 else (0, (4, 3))
            width = 0.85 + 5 * abs(rho)
            label = f"{rho:+.3f}".replace("-", "−")
        else:
            edge_color, line_style, label = MUTED, "dotted", "undefined"
            width = 0.85
        nx.draw_networkx_edges(graph, positions, ax=axis, edgelist=[(focal_id, peer)],
                               width=width, edge_color=edge_color, style=line_style)
        midpoint = (np.array(positions[focal_id]) + np.array(positions[peer])) / 2
        axis.text(*midpoint, label, ha="center", va="center", color=edge_color, size=13.0,
                  weight="bold", bbox={"facecolor": "white", "edgecolor": "none", "pad": 2})
    nx.draw_networkx_nodes(graph, positions, ax=axis, nodelist=[focal_id], node_size=1180,
                           node_color="white", edgecolors=navy, linewidths=1.8)
    for node in graph:
        color = PANEL_COLORS[node]
        outline = tuple(0.67 * component for component in to_rgb(color))
        nx.draw_networkx_nodes(graph, positions, ax=axis, nodelist=[node], node_size=680,
                               node_color=color, edgecolors=outline, linewidths=1.8)
        x, y = positions[node]
        offset = 24 if y > 0.6 else -24
        axis.annotate(PANEL_LABELS[node], (x, y), xytext=(0, offset), textcoords="offset points",
                      ha="center", va="bottom" if offset > 0 else "top", size=12.5, weight="bold", color=INK,
                      bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8})
    axis.set(xlim=(-0.12, 1.12), ylim=(0, 1))
    axis.set_axis_off()

    key = figure.add_axes((0.633, 0.125, 0.336, 0.64))
    key.set(xlim=(0, 1), ylim=(0, 1))
    key.set_axis_off()
    key.add_patch(FancyBboxPatch((0.007, 0.008), 0.986, 0.984, boxstyle="round,pad=0.006,rounding_size=0.025",
                                 edgecolor=navy, facecolor="white", linewidth=1.5))
    key.text(0.055, 0.895, "Reading the edges", size=14.5, color=navy, weight="bold")
    for y, line_style, color, label in [(0.808, "-", positive, "Positive rank correlation"),
                                        (0.728, (0, (4, 3)), negative, "Negative rank correlation")]:
        key.plot([0.059, 0.180], [y, y], ls=line_style, color=color, lw=2.4)
        key.text(0.218, y, label, va="center", size=11.6, color=INK)
    key.text(0.058, 0.646, "Wider lines indicate larger |ρ|.", size=10.6, color=MUTED)
    key.plot([0.055, 0.94], [0.602, 0.602], color=FAINT, lw=1)
    key.text(0.055, 0.507, "How to interpret ρ", size=14.2, color=navy, weight="bold")
    key.text(0.058, 0.421, "Each target contributes one pair of scores.", size=10.7, color=INK)
    key.text(0.058, 0.317, "+1", size=12, weight="bold", color=positive)
    key.text(0.186, 0.317, "Identical target rankings", size=10.8, color=INK)
    key.text(0.058, 0.220, "0", size=12, weight="bold", color=MUTED)
    key.text(0.186, 0.220, "Zero rank correlation", size=10.8, color=INK)
    key.text(0.058, 0.123, "−1", size=12, weight="bold", color=negative)
    key.text(0.186, 0.123, "Opposite target rankings", size=10.8, color=INK)
    figure.text(0.05, 0.079, "The ring identifies the focal program. All primary peers are shown, "
                "including those with correlations near zero.", size=10.5, color=MUTED)
    figure.text(0.05, 0.043, "Edges summarize how expression programs respond across activations. "
                "The direction of any regulatory effect remains undetermined.", size=10.5, color=MUTED)
    return figure
