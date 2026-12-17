"""Draw the frozen Norman reference network and its Wessels repeats on one fixed node layout."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np
import pandas as pd

from .network_layout import network_layout


def plot_link_replication(comparison, output_dir):
    """Draw every reference link and its qualifying same-sign repeats with common edge and position scales."""
    edges = pd.read_csv(comparison)
    nodes = network_layout().set_index("program_id")
    expected_nodes = set(nodes.index)
    repeated = edges.wessels_repeated
    if (len(edges) != 29 or set(edges.program_a).union(edges.program_b) != expected_nodes
            or edges.duplicated(["program_a", "program_b"]).any() or not edges.program_a.lt(edges.program_b).all()
            or not edges.norman_sign.isin(["positive", "negative"]).all() or repeated.dtype != bool
            or not edges.norman_weight.between(.35, 1).all()
            or not edges.loc[repeated, "wessels_min_aligned_rho"].between(.35, 1).all()):
        raise ValueError("The figure requires all 29 signed Norman links and a valid replication decision for each.")
    positions = {program: (row.x, row.y) for program, row in nodes.iterrows()}
    labels = nodes.label.to_dict()
    labels.update({"oxphos_complex_III_IV_V": "Complexes\nIII/IV", "oxphos_complex_V": "ATP\nsynthase",
                   "pyrimidine_dntp_synthesis": "Pyrimidine /\ndNTP synth."})
    families = {
        "RNA and translation": ("#DED1ED", "#8A6BA7"),
        "Metabolism": ("#F5D398", "#B5833A"),
        "Respiration": ("#AEDCE3", "#428794"),
        "Degradation": ("#F2C2B6", "#B97464"),
    }
    colors = {"positive": "#6E5038", "negative": "#227696"}
    output_dir.mkdir(parents=True, exist_ok=True)
    key = nodes.assign(label=nodes.label.str.replace("\n", " ", regex=False))
    key.to_csv(output_dir / "network-node-coordinates.csv")
    rc = {"font.family": "DejaVu Sans", "font.size": 10, "text.color": "#24313A",
          "svg.fonttype": "none", "svg.hashsalt": "knockdown-link-replication"}
    with plt.rc_context(rc):
        fig, axes = plt.subplots(1, 2, figsize=(15.5, 7.9))
        fig.subplots_adjust(left=.015, right=.985, bottom=.152, top=.867, wspace=.035)
        screens = [("Norman", "K562 activation", edges, "norman_weight"),
                   ("Wessels", "THP-1 knockdown", edges.loc[repeated], "wessels_min_aligned_rho")]
        for ax, (screen, cell_line, links, weight_column) in zip(axes, screens):
            graph = nx.Graph()
            graph.add_nodes_from(nodes.index)
            graph.add_edges_from(links[["program_a", "program_b"]].itertuples(index=False, name=None))
            for link in links.sort_values(weight_column).itertuples(index=False):
                endpoints = link.program_a, link.program_b
                weight = getattr(link, weight_column)
                lines = nx.draw_networkx_edges(
                    graph, positions, edgelist=[endpoints], ax=ax, arrows=False,
                    width=.85+5.4*(weight-.35), alpha=.20+.77*(1-np.exp(-6.5*(weight-.35))),
                    edge_color=colors[link.norman_sign], style="solid" if link.norman_sign == "positive" else "dashed")
                lines.set_gid(f"{screen}-link-{link.program_a}--{link.program_b}")
            for family, (fill, outline) in families.items():
                members = nodes.index[nodes.family.eq(family)].tolist()
                nx.draw_networkx_nodes(graph, positions, nodelist=members, node_size=225,
                                       node_color=fill, edgecolors=outline, linewidths=1.1, ax=ax)
            ax.set(xlim=(-4.28, 4.93), ylim=(-4.12, 3.24), aspect="equal")
            for program, row in nodes.iterrows():
                label = ax.text(row.x+row.label_dx, row.y+row.label_dy, labels[program],
                                fontsize=9.5, linespacing=1.07, ha="center", va="center",
                                color="#263138")
                label.set_gid(f"{screen}-label-{program}")
            ax.set_axis_off()
            count_label = "29 reference links" if screen == "Norman" else f"{len(links)} of 29 links repeated"
            ax.text(.035, 1.092, screen, transform=ax.transAxes, fontsize=17.5, weight="semibold")
            ax.text(.035, 1.031, f"{cell_line}  ·  {count_label}", transform=ax.transAxes,
                    fontsize=10.8, color="#4D5D64")
        family_key = [Line2D([], [], ls="", marker="o", markerfacecolor=fill, markeredgecolor=rim,
                             markersize=9, label=family) for family, (fill, rim) in families.items()]
        fig.legend(handles=family_key, loc="lower center", bbox_to_anchor=(.5, .068), ncol=4,
                   frameon=False, handlelength=1.2, columnspacing=2.2, fontsize=10.1)
        link_key = [Line2D([], [], color=colors["positive"], lw=1.7, label="Positive"),
                    Line2D([], [], color=colors["negative"], lw=1.7, ls="--", label="Negative")]
        for strength in [.35, .60]:
            link_key.append(Line2D([], [], color="#3A4449", lw=.85+5.4*(strength-.35),
                                   alpha=.20+.77*(1-np.exp(-6.5*(strength-.35))),
                                   label=f"|ρ| {strength:.2f}"))
        fig.legend(handles=link_key, loc="lower center", bbox_to_anchor=(.5, .024), ncol=4,
                   frameon=False, handlelength=2.55, columnspacing=2.2, fontsize=9.6)
        fig.savefig(output_dir / "norman-wessels-networks.png", dpi=220, metadata={"Software": "Matplotlib / NetworkX"})
        fig.savefig(output_dir / "norman-wessels-networks.svg", metadata={"Date": None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--comparison", type=Path, default=Path("results/knockdown_replication/link-comparison.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/knockdown_replication/figures"))
    args = parser.parse_args()
    plot_link_replication(args.comparison, args.output_dir)
