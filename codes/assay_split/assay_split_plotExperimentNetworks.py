"""Plot crossed-half RNA-program associations for five Norman development experiments."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx
import numpy as np
import pandas as pd

from .network_program_positions import network_program_positions


def plot_experiment_networks(result_dir: Path, output_dir: Path, endpoints: Path) -> None:
    """Draw up to 24 qualifying signed links per view on shared coordinates and save the exact links."""
    experiments = {
        "split_cells": {"all_scales": "Split-cell repeatability"},
        "feature_ablation": {"calibrated": "Calibrated sum", "full_ridge": "Sum + difference + product"},
        "direction_errors": {"calibrated_errors": "Signed prediction errors"},
        "shallow_tree": {"calibrated": "Calibrated sum", "tree": "Shallow tree"},
        "addition_scales": {"log_addition": "Log₂ addition", "linear_addition": "Linear addition"},
    }
    table = pd.read_csv(result_dir / "network-edges.csv")
    nodes = network_program_positions(pd.read_csv(endpoints)).set_index("program_id")
    expected = {(exp, view) for exp, views in experiments.items() for view in views}
    counts = table.groupby(["experiment", "view"]).size()
    if (set(counts.index) != expected or not counts.eq(len(nodes)*(len(nodes)-1)//2).all()
            or not table["eligible"].isin([True, False]).all()
            or not table.program_a.lt(table.program_b).all()
            or table.duplicated(["experiment", "view", "program_a", "program_b"]).any()
            or set(table.program_a).union(table.program_b) != set(nodes.index)):
        raise ValueError("The edge table must contain each unordered program pair once in each view.")
    qualified = table.loc[table.eligible].copy()
    if (not qualified.sign.isin(["positive", "negative"]).all()
            or not qualified.weight.between(.35, 1).all() or not qualified.shared_markers.eq(0).all()):
        raise ValueError("Eligible links must be signed, meet the weight threshold and have disjoint markers.")
    displayed = qualified.sort_values(["experiment", "view", "weight", "program_a", "program_b"],
                                      ascending=[True, True, False, True, True])
    displayed = displayed.groupby(["experiment", "view"], sort=False).head(24).copy()
    displayed.insert(2, "display_rank", displayed.groupby(["experiment", "view"]).cumcount() + 1)
    output_dir.mkdir(parents=True, exist_ok=True)
    nodes.to_csv(output_dir / "network-node-key.csv")
    displayed.to_csv(output_dir / "displayed-network-edges.csv", index=False)
    positions = {name: (row.x, row.y) for name, row in nodes.iterrows()}
    palette = {"positive": "#AA512B", "negative": "#236789"}
    style = {"font.family": "DejaVu Sans", "text.color": "#263134",
             "svg.fonttype": "none", "svg.hashsalt": "norman-program-networks"}
    handles = [Line2D([], [], color=color, linestyle="-" if sign=="positive" else "--", lw=1.6,
                      label=sign.capitalize()) for sign, color in palette.items()]
    with plt.rc_context(style):
        for experiment, views in experiments.items():
            nviews = len(views)
            fig, axes = plt.subplots(1, nviews, figsize=(6.0*nviews, 3.85), squeeze=False)
            fig.subplots_adjust(left=.012, right=.988, bottom=.12, top=.88, wspace=.04)
            for ax, (view, view_label) in zip(axes.flat, views.items()):
                links = displayed.loc[displayed.experiment.eq(experiment) & displayed.view.eq(view)]
                graph = nx.from_pandas_edgelist(links, "program_a", "program_b", edge_attr=["weight", "sign"])
                active = list(graph.nodes)
                if nodes.loc[active, ["x", "y", "color"]].isna().any().any():
                    raise ValueError("A displayed program is missing a position or color.")
                for u, v, edge in sorted(graph.edges(data=True), key=lambda item: item[2]["weight"]):
                    strength = np.clip((edge["weight"] - .35) / .30, 0, 1)
                    nx.draw_networkx_edges(graph, positions, edgelist=[(u, v)], ax=ax, arrows=False,
                                           width=.75 + 1.85*strength, alpha=.30 + .66*strength,
                                           edge_color=palette[edge["sign"]],
                                           style="solid" if edge["sign"] == "positive" else "dashed")
                nx.draw_networkx_nodes(graph, positions, nodelist=active, node_size=48,
                                       node_color=nodes.loc[active, "color"], edgecolors="#414c50", linewidths=.55, ax=ax)
                for p in active:
                    row = nodes.loc[p]
                    side = np.sign(row.x)
                    ax.text(row.x+side*.065, row.y, row.short_label, size=8.4,
                            ha="left" if side > 0 else "right", va="center")
                if not active:
                    ax.text(0, 0, "0 links", ha="center", va="center", fontsize=10)
                ax.set_title(view_label, fontsize=11, pad=4)
                ax.set(xlim=(-2.36, 2.36), ylim=(-1.04, 1.04))
                ax.set_axis_off()
            fig.legend(handles=handles, ncol=2, loc="lower center", bbox_to_anchor=(.5, .015),
                       handlelength=1.9, columnspacing=1.4, frameon=False, fontsize=8.5)
            fig.savefig(output_dir / f"{experiment}.png", dpi=200, metadata={"Software": "CDSE"})
            fig.savefig(output_dir / f"{experiment}.svg", metadata={"Date": None})
            plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-dir", type=Path, default=Path("results/program_repeatability/networks"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/program_repeatability/networks/figures"))
    parser.add_argument("--endpoints", type=Path, default=Path("results/shared_panel_freeze/endpoints.csv"))
    options = parser.parse_args()
    plot_experiment_networks(options.result_dir, options.output_dir, options.endpoints)
