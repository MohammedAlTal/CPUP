"""Draw the prespecified predictive links from each measured readout to held-out RNA programs."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np
import pandas as pd

from ..program_repeatability.program_labels import PROGRAM_LABELS


def plot_conditional_links(table, output_dir):
    """Use a shared two-bank NetworkX layout to compare conditional predictive contributions."""
    data = pd.read_csv(table)
    edges = data.loc[data.shown].copy()
    sources = {"glycolytic_enzymes": .74, "g1s_replication": .26}
    # Order shared destinations by their incident sources to keep straight-line crossings sparse.
    positions = edges.assign(source_height=edges.measured.map(sources)).groupby("panel_id").source_height.mean()
    ordered = positions.sort_index().sort_values(ascending=False, kind="stable").index.tolist()
    heights = np.linspace(.91, .09, len(ordered)) if len(ordered) > 1 else [.5] * len(ordered)
    coords = {**{n: (0., y) for n, y in sources.items()},
              **{n: (.71, y) for n, y in zip(ordered, heights)}}
    max_gain = max(edges.conditional_mae_gain.max(), 1e-12) if len(edges) else 1.
    ink, positive, negative = "#283339", "#217969", "#AA4D3B"
    output_dir = Path(output_dir)
    output_dir.mkdir(exist_ok=True, parents=True)
    with plt.rc_context({"font.family":"DejaVu Sans", "svg.fonttype":"none", "svg.hashsalt":"conditional-center-rna"}):
        fig, axes = plt.subplots(1, 2, figsize=(10.2, max(3.55, 1.9 + .39*len(ordered))))
        fig.subplots_adjust(left=.02, right=.98, bottom=.20, top=.84, wspace=.12)
        for ax, (dataset, title) in zip(axes, [("norman", "Norman"), ("wessels", "Wessels")]):
            links = edges.loc[edges.dataset.eq(dataset)]
            graph = nx.DiGraph()
            graph.add_nodes_from(coords)
            graph.add_edges_from(links[["measured","panel_id"]].itertuples(index=False, name=None))
            widths = .9 + 3.4 * links.conditional_mae_gain.to_numpy() / max_gain
            colors = np.where(links.median_standardized_beta.gt(0), positive, negative)
            nx.draw_networkx_edges(graph, coords, edgelist=list(links[["measured","panel_id"]].itertuples(index=False, name=None)),
                                   width=widths, edge_color=colors.tolist(), arrows=False, ax=ax)
            active = set(links.panel_id)
            nx.draw_networkx_nodes(graph, coords, nodelist=list(sources), node_size=90, node_color="#AD7829",
                                   linewidths=.8, edgecolors="white", ax=ax)
            nx.draw_networkx_nodes(graph, coords, nodelist=ordered, node_size=58,
                                   node_color=[ink if n in active else "#D2D7D8" for n in ordered],
                                   linewidths=.8, edgecolors="white", ax=ax)
            for n, (_, y) in coords.items():
                if n in sources:
                    ax.text(-.045, y, "Glycolysis" if n == "glycolytic_enzymes" else "G1/S",
                            ha="right", va="center", color=ink, fontsize=9)
                else:
                    ax.text(.755, y, PROGRAM_LABELS[n], va="center", fontsize=8.5,
                            color=ink if n in active else "#788286")
            ax.text(0., 1.04, "Measured", ha="center", fontsize=8, color="#647176")
            ax.text(.71, 1.04, "Predicted", ha="left", fontsize=8, color="#647176")
            ax.set_title(title, fontsize=13, fontweight="semibold", loc="left", color=ink, pad=13)
            ax.set(xlim=(-.34, 1.64), ylim=(-.025, 1.11))
            ax.set_axis_off()
        handles = []
        for present, c, label in [(edges.median_standardized_beta.gt(0).any(), positive, "Positive coefficient"),
                                  (edges.median_standardized_beta.lt(0).any(), negative, "Negative coefficient")]:
            if present:
                handles.append(Line2D([], [], color=c, lw=2.4, label=label))
        handles.append(Line2D([], [], color="#D2D7D8", marker="o", linestyle="none",
                              markersize=5, label="Selected in other screen only"))
        if len(edges):
            for fraction in (.25, .75):
                handles.append(Line2D([], [], color="#748085", lw=.9+3.4*fraction,
                                      label=f"{fraction*max_gain:.3f} MAE gain"))
        fig.legend(handles=handles, ncols=len(handles), frameon=False, loc="lower center",
                   fontsize=8.6, bbox_to_anchor=(.5,.045), handlelength=1.8)
        fig.savefig(output_dir / "conditional-predictive-links.png", dpi=260)
        fig.savefig(output_dir / "conditional-predictive-links.svg", metadata={"Date":None})
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, default=Path("results/cross_panel_review/conditional-links.csv"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/cross_panel_review/figures"))
    args = parser.parse_args()
    plot_conditional_links(args.table, args.output_dir)
