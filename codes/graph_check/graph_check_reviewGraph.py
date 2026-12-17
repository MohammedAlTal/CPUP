"""Review matched real, missing and rewired hidden-program graphs on the two registered RNA screens."""
import argparse
from pathlib import Path

import pandas as pd

from .graph_consensus import graph_consensus
from .held_link_signs import held_link_signs
from .graph_relationships import graph_relationships
from .review_predictions import review_predictions
from .summarize_graph_losses import summarize_graph_losses


def review_graph(root, model_dir, output):
    """Verify registered predictions and real/null structure, then save whole-pair effects and graph evidence."""
    results = root / "results"
    marker_design = pd.read_csv(results / "cross_panel_inputs/marker-design.csv")
    tables = {}
    for dataset in ("norman", "wessels"):
        data = pd.read_csv(model_dir / f"{dataset}-predictions.csv.gz")
        reference = review_predictions(data, results / "cross_panel_models" / f"{dataset}-predictions.csv.gz", dataset)
        summaries = summarize_graph_losses(data, reference)
        edges = pd.read_csv(model_dir / f"{dataset}-edges.csv.gz")
        consensus, matched = graph_consensus(edges, marker_design)
        sign_counts, held_edges = held_link_signs(results / "cross_panel_inputs" / f"{dataset}.npz", edges)
        summaries.update({"held-sign-check": sign_counts, "held-real-edges": held_edges, "graph-consensus": consensus, "outer-rewiring-audit": matched,
                          "relationships": graph_relationships(data, reference)})
        for name, table in summaries.items():
            tables.setdefault(name, []).append(table.assign(dataset=dataset))
    output.mkdir(parents=True, exist_ok=True)
    for name, fragments in tables.items():
        pd.concat(fragments, ignore_index=True).to_csv(output / (name + ".csv"), index=False, float_format="%.12g")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--model-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_graph(args.root, args.model_dir or args.root / "results/cross_panel_graph",
                 args.output_dir or args.root / "results/cross_panel_graph_review")
