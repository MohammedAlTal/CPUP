"""Draw each Norman association once and summarize replication in the Wessels screen."""
import argparse
from io import StringIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch
from matplotlib.path import Path as PlotPath
import networkx as nx
import pandas as pd

from ..cross_panel_graph_visuals.panel_positions import COLORS
from ..cross_panel_review.endpoint_groups import endpoint_groups
from ..program_repeatability.program_labels import PROGRAM_LABELS
from .program_link_layout import HUB_POSITIONS, NEIGHBORHOOD_POSITIONS, PARTNER_ROWS


def plot_program_link_summary(comparison, output_dir):
    """Separate hub links from the remaining neighborhoods, preserving every signed association."""
    edges = pd.read_csv(comparison)
    graph = nx.from_pandas_edgelist(edges, "program_a", "program_b")
    expected = set(HUB_POSITIONS) | set(NEIGHBORHOOD_POSITIONS)
    neighbors = set().union(*(set(graph[hub]) for hub in HUB_POSITIONS)) - HUB_POSITIONS.keys()
    if (set(graph) != expected or neighbors != PARTNER_ROWS.keys()
            or graph.number_of_edges() != 29 or len(edges) != 29 or nx.number_of_selfloops(graph)
            or edges.wessels_repeated.dtype != bool or not edges.norman_weight.between(.35, 1).all()
            or not edges.norman_sign.isin(["positive", "negative"]).all()
            or edges.norman_eligible_pairs.nunique() != 1 or edges.wessels_eligible_pairs.nunique() != 1):
        raise ValueError("Expected the archived 29 signed associations among the 13 illustrated programs.")
    hub_count = sum(a in HUB_POSITIONS or b in HUB_POSITIONS for a, b in graph.edges)
    groups = endpoint_groups().endpoint_group
    labels = dict(PROGRAM_LABELS, mitochondrial_ribosome="Mitochondrial\nribosome",
                  oxphos_complex_V="ATP synthase", ribosome_biogenesis_nucleolar="Ribosome biogenesis",
                  pyrimidine_dntp_synthesis="Pyrimidine / dNTP synthesis",
                  serine_glycine_one_carbon="Ser/Gly/one-carbon")
    group_labels = {"Respiration and mitochondria": "Respiration", "Metabolism": "Metabolism",
                    "RNA and translation": "RNA / translation", "Degradation": "Degradation"}
    ink, muted, positive, negative = "#243238", "#536562", "#237766", "#AB3947"
    style = {"font.family": "DejaVu Sans", "text.color": ink, "svg.fonttype": "none",
             "svg.hashsalt": "course-program-link-replication"}
    width, height = 660, 470
    with plt.rc_context(style):
        fig = plt.figure(figsize=(width / 72, height / 72), facecolor="white")
        ax = fig.add_axes((0, 0, 1, 1), xlim=(0, width), ylim=(0, height), aspect="equal")
        ax.set_axis_off()
        ax.text(18, 450, "Norman · K562 activation", fontsize=14, weight="bold", va="center")
        ax.text(642, 450, f"{edges.norman_eligible_pairs.iat[0]} gene pairs   ·   {len(graph)} programs   ·   {len(edges)} links",
                fontsize=9.6, color=muted, ha="right", va="center")
        ax.text(18, 422, "Links to the two most connected programs", fontsize=10, weight="semibold")
        ax.text(642, 422, f"{hub_count} links", fontsize=9, color=muted, ha="right")
        ax.plot([18, 642], [215, 215], color="#D3DCD8", lw=.8)
        ax.text(18, 196, "Links among the other programs", fontsize=10, weight="semibold")
        ax.text(642, 196, f"{len(edges) - hub_count} links", fontsize=9, color=muted, ha="right")

        row_left, row_right = 247, 413
        weight_span = edges.norman_weight.max() - .35
        for row in edges.sort_values("norman_weight").itertuples():
            a, b = row.program_a, row.program_b
            control = None
            if a in HUB_POSITIONS and b in HUB_POSITIONS:
                start, end = HUB_POSITIONS[a], HUB_POSITIONS[b]
            elif a in HUB_POSITIONS or b in HUB_POSITIONS:
                hub, partner = (a, b) if a in HUB_POSITIONS else (b, a)
                start = HUB_POSITIONS[hub]
                end = (row_left if start[0] < row_left else row_right, PARTNER_ROWS[partner])
                rise = end[1] - start[1]
                if abs(rise) > 50:
                    control = ((start[0] + end[0]) / 2, (start[1] + end[1]) / 2 + rise * .24)
            else:
                start, end = NEIGHBORHOOD_POSITIONS[a][:2], NEIGHBORHOOD_POSITIONS[b][:2]
            path = (PlotPath([start, end], [PlotPath.MOVETO, PlotPath.LINETO]) if control is None
                    else PlotPath([start, control, end], [PlotPath.MOVETO, PlotPath.CURVE3, PlotPath.CURVE3]))
            strength = (row.norman_weight - .35) / weight_span if weight_span else 0.
            is_positive = row.norman_sign == "positive"
            line = PathPatch(path, facecolor="none", edgecolor=positive if is_positive else negative,
                             lw=.95 + 1.95 * strength, alpha=.48 + .50 * strength,
                             linestyle="solid" if is_positive else (0, (3.1, 2.2)), capstyle="round",
                             gid=f"association-{a}--{b}", zorder=1)
            ax.add_patch(line)

        for name, (x, y) in HUB_POSITIONS.items():
            left = x < row_left
            ax.add_patch(Circle((x, y), radius=8.3, fc=COLORS[groups[name]], ec="white", lw=1.25,
                                gid=f"hub-{name}", zorder=3))
            ax.text(x - 13 if left else x + 13, y, labels[name], fontsize=10.5, weight="semibold",
                    va="center", ha="right" if left else "left", linespacing=1.08, gid=f"hub-label-{name}")
        for name, y in PARTNER_ROWS.items():
            color = COLORS[groups[name]]
            # The two ends of each label box are ports for the same program.
            ax.add_patch(FancyBboxPatch((row_left, y - 8.5), row_right - row_left, 17,
                                        boxstyle="round,pad=0,rounding_size=8.5", facecolor="white",
                                        edgecolor=to_rgba(color, .51), lw=.8, gid=f"row-{name}", zorder=2))
            ax.add_patch(Circle((row_left + 10, y), radius=6.2, fc=color, ec="none", zorder=3))
            ax.text(row_left + 21, y, labels[name], fontsize=9.55, va="center", zorder=4, gid=f"row-label-{name}")
        for name, (x, y, dy) in NEIGHBORHOOD_POSITIONS.items():
            ax.add_patch(Circle((x, y), radius=6.7, fc=COLORS[groups[name]], ec="white", lw=1.0,
                                gid=f"neighbor-{name}", zorder=3))
            label = "Pyrimidine / dNTP\nsynthesis" if name == "pyrimidine_dntp_synthesis" else labels[name]
            ax.text(x, y + dy, label, fontsize=9.1, va="center", ha="center", gid=f"neighbor-label-{name}")

        for x, (group, short) in zip([24, 96, 164, 255], group_labels.items()):
            ax.add_patch(Circle((x, 49), radius=3.25, fc=COLORS[group], ec="none"))
            ax.text(x + 7, 49, short, va="center", fontsize=8.5)
        for x, (label, color, pattern) in zip([474, 563], [("Positive", positive, "-"), ("Negative", negative, (0, (3, 2)))]):
            ax.plot([x, x + 23], [49, 49], color=color, lw=1.8, ls=pattern)
            ax.text(x + 28, 49, label, fontsize=8.5, va="center")
        ax.plot([18, 642], [35, 35], color="#CAD4D0", lw=.85)
        ax.text(18, 16, "Wessels · THP-1 knockdown", fontsize=10.5, weight="semibold", va="center")
        ax.text(205, 16, f"{edges.wessels_eligible_pairs.iat[0]} gene pairs", fontsize=9, color=muted, va="center")
        ax.text(642, 16, f"{edges.wessels_repeated.sum()} of {len(edges)} Norman links replicated",
                fontsize=11.2, weight="semibold", ha="right", va="center")
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / "program-link-replication.png", dpi=300, metadata={"Software": "Matplotlib / NetworkX"})
        with StringIO() as vector:
            fig.savefig(vector, format="svg", metadata={"Date": None})
            svg = "\n".join(line.rstrip() for line in vector.getvalue().splitlines()) + "\n"
            (out / "program-link-replication.svg").write_text(svg, encoding="utf-8")
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison", type=Path, default=Path("results/knockdown_replication/link-comparison.csv"),
                        help="Archived or recomputed signed link comparison table")
    parser.add_argument("--output-dir", type=Path, default=Path("results/knockdown_replication/figures"),
                        help="Destination for the manuscript PNG and editable SVG")
    args = parser.parse_args()
    plot_program_link_summary(args.comparison, args.output_dir)
