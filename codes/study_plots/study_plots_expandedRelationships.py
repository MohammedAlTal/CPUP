"""Draw measured and forecast RNA co-response across the same 27 Norman double activations."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx

from study_plots_expandedCorrelations import expanded_correlations


# Points and label offsets are fixed between panels. They carry no score information.
NODES = {
    "glycolytic_enzymes": ("Glycolysis", (2.0, 1.55), "#276973"),
    "g1s_replication": ("G1/S replication", (3.72, 1.55), "#AA4F25"),
    "erythroid_output": ("Erythroid output", (2.0, -0.20), "#98324F"),
    "mhci_loading": ("MHC-I loading", (3.72, -0.20), "#69502B"),
    "oxphos_complex_I": ("OXPHOS\ncomplex I", (0.81, 0.05), "#3D578C"),
    "oxphos_complex_V": ("OXPHOS\ncomplex V", (0.81, 1.30), "#3D578C"),
    "ribosome_biogenesis_nucleolar": ("Ribosome biogenesis", (5.10, 1.93), "#447263"),
    "translation_initiation_elongation": ("Translation", (5.10, -0.58), "#447263"),
    "unfolded_protein_response": ("Unfolded protein response", (-0.28, -0.96), "#695181"),
    "proteasome_core": ("Proteasome core", (-0.28, 2.31), "#695181"),
}
# Labels face outward from each local group of edges.
NODE_LABELS = {
    "glycolytic_enzymes": (0, .16, "center", "bottom"),
    "g1s_replication": (0, .16, "center", "bottom"),
    "erythroid_output": (0, -.16, "center", "top"),
    "mhci_loading": (0, -.16, "center", "top"),
    "oxphos_complex_I": (-.16, 0, "right", "center"),
    "oxphos_complex_V": (-.16, 0, "right", "center"),
    "ribosome_biogenesis_nucleolar": (.10, .14, "right", "bottom"),
    "translation_initiation_elongation": (.10, -.15, "right", "top"),
    "unfolded_protein_response": (.14, -.08, "left", "top"),
    "proteasome_core": (.14, .08, "left", "bottom"),
}
# Offset the printed values along the two original diagonals to clear their crossing.
LABEL_FRACTIONS = {
    frozenset(("g1s_replication", "erythroid_output")): 0.31,
    frozenset(("glycolytic_enzymes", "mhci_loading")): 0.34,
}
# Place labels beside the two shortest bridges to keep their line styles visible.
LABEL_LIFTS = {
    frozenset(("oxphos_complex_V", "glycolytic_enzymes")): .115,
    frozenset(("oxphos_complex_I", "erythroid_output")): -.115,
}
POSITIVE = "#24577D"
NEGATIVE = "#B44632"


def plot_expanded_relationships(edges, output):
    """Draw both networks with one thickness scale and print each displayed coefficient."""
    graph = nx.Graph()
    graph.add_nodes_from(NODES)
    shown = edges.loc[edges.displayed]
    graph.add_edges_from(zip(shown.program_a, shown.program_b))
    positions = {node: info[1] for node, info in NODES.items()}
    node_colors = [NODES[node][2] for node in graph]
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "cpup-expanded-figure-3"})
    figure, axes = plt.subplots(1, 2, figsize=(15.8, 6.3))
    figure.subplots_adjust(left=.007, right=.993, bottom=.105, top=.900, wspace=.047)
    for axis, key, heading in zip(axes, ["measured_rho", "predicted_rho"], ["Measured RNA", "Model predictions"]):
        axis.set_aspect("equal")
        axis.set_xlim(-.51, 5.41)
        axis.set_ylim(-1.26, 2.61)
        axis.axis("off")
        axis.set_title(heading, fontsize=18, weight="bold", color="#202D39", pad=6)
        for row in shown.itertuples():
            a, b, rho = row.program_a, row.program_b, getattr(row, key)
            color = POSITIVE if rho >= 0 else NEGATIVE
            # Clip straight edges behind the nodes and distinguish even the weakest sign.
            nx.draw_networkx_edges(graph, positions, edgelist=[(a, b)], ax=axis,
                edge_color=color, width=.92 + 4.0 * abs(rho), alpha=.74 + .26 * abs(rho),
                style="solid" if rho >= 0 else (0, (3.4, 2.15)))
            xa, ya = positions[a]
            xb, yb = positions[b]
            edge = frozenset((a, b))
            t = LABEL_FRACTIONS.get(edge, .5)
            y_text = ya + t * (yb - ya) + LABEL_LIFTS.get(edge, 0)
            axis.text(xa + t * (xb - xa), y_text, f"{rho:+.3f}".replace("-", "−"),
                ha="center", va="center", color=color, fontsize=7.5, weight="bold", zorder=3,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": .9})
        nx.draw_networkx_nodes(graph, positions, ax=axis, node_color=node_colors,
            node_size=430, edgecolors="white", linewidths=.85)
        for node, (label, (x, y), _) in NODES.items():
            dx, dy, ha, va = NODE_LABELS[node]
            axis.text(x + dx, y + dy, label, ha=ha, va=va, fontsize=7.7, weight="semibold",
                      color="#273039", linespacing=1.02, zorder=5)
    handles = [
        Line2D([], [], color=POSITIVE, lw=2.6, label="Positive correlation"),
        Line2D([], [], color=NEGATIVE, lw=2.6, ls=(0, (3.4, 2.15)), label="Negative correlation"),
        Line2D([], [], lw=0, label="Thicker lines indicate stronger |ρ|"),
    ]
    figure.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .022), frameon=False,
                  ncol=3, handlelength=2.3, columnspacing=2.1, fontsize=10)
    output.mkdir(parents=True, exist_ok=True)
    for ext in ["svg", "png"]:
        metadata = {"Date": None} if ext == "svg" else {}
        figure.savefig(output / f"study_paper_expandedNetwork.{ext}", dpi=250, facecolor="white", metadata=metadata)
    svg = output / "study_paper_expandedNetwork.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2],
                        help="CPUP repository root containing the released study tables")
    parser.add_argument("--output", type=Path, help="Output directory (default: paper/study_paper in the checkout)")
    args = parser.parse_args()
    destination = args.output or args.root / "paper/study_paper"
    correlations = expanded_correlations(args.root)
    plot_expanded_relationships(correlations, destination)
    correlations.to_csv(destination / "study_paper_expandedEdges.csv", index=False, float_format="%.12g")
