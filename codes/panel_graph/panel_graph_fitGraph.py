"""Fit signed graph-regularized measured-panel ridge and ensemble models on frozen pair folds."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..cross_panel_graph_edges import marker_eligible
from .held_graphs import held_graphs
from .inner_scores import inner_scores
from .panel_views import panel_views
from .scope_paths import scope_paths
from .verify_no_graph import verify_no_graph


def fit_graph(root, dataset, output):
    """Learn each graph and tune it inside the pair folds, check the baseline, and archive all held-out forecasts."""
    input_dir = root / "results/cross_panel_inputs"
    path = input_dir / (dataset+".npz")
    archive = root / "results/cross_panel_models" / f"{dataset}-predictions.csv.gz"
    primary_seed, n_pairs = {"norman": (4480, 104), "wessels": (4500, 136)}[dataset]
    with np.load(path, allow_pickle=False) as f:
        data = dict(f)
    folds, pairs = data["folds"], data["pair_ids"]
    if (len(pairs) != n_pairs or len(set(pairs)) != n_pairs or data["seeds"][0] != primary_seed
        or set(folds) != {1, 2, 3, 4, 5} or list(data["centers"]) != ["glycolytic_enzymes","g1s_replication"]):
        raise ValueError("The pair cohort, folds, cell split or two-score assay does not match the protocol.")
    hidden, scale, features, truth, residual = panel_views(data)
    eligible = marker_eligible(input_dir / "marker-design.csv", hidden)
    strengths = np.array([0., .01, .1, 1., 10.])
    seeds = list(range(448000, 448020))
    graphs = ["real", *(f"rewire_{i:02d}" for i in range(1, len(seeds)+1))]
    levels = sorted(set(map(int, folds)))
    scopes = [*combinations(levels, 2), *((outer,) for outer in levels)]
    scores = {outer: np.zeros((len(graphs), len(strengths))) for outer in levels}
    cache = {}
    diagnostics, edges, forecasts, tuning, coefficients = [], [], [], [], []
    with threadpool_limits(limits=1):
        for omit in scopes:
            fits, checks, links = scope_paths(folds, omit, residual, eligible, seeds, strengths, features, truth, hidden)
            cache[omit] = fits
            diagnostics.extend(checks)
            edges.extend(links)
            if len(omit) == 2:
                for outer, inner in (omit, omit[::-1]):
                    for fit, x, y in zip(fits, features, truth):
                        scores[outer] += inner_scores(fit, x[0], y, folds == inner)
        for outer in levels:
            errors = scores[outer] / (2 * (folds != outer).sum() * len(hidden))
            chosen = np.argmin(errors, axis=1)
            tuning.append(dict(outer_fold=outer, graph="none", strength=0., inner_ridge_mae=errors[0,0], selected=True))
            for name, curve, k in zip(graphs, errors, chosen):
                tuning.extend(dict(outer_fold=outer, graph=name, strength=s, inner_ridge_mae=v, selected=j==k)
                              for j,(s,v) in enumerate(zip(strengths, curve)))
            frames, weights = held_graphs(dataset, outer, folds, pairs, hidden, scale, features, truth, cache,
                                         chosen, strengths, graphs)
            forecasts.extend(frames)
            coefficients.extend(weights)
    predictions = pd.concat(forecasts, ignore_index=True)
    replay = verify_no_graph(predictions, archive, primary_seed)
    output.mkdir(parents=True, exist_ok=True)
    results = {"predictions.csv.gz": predictions, "edges.csv.gz": pd.DataFrame(edges).assign(dataset=dataset),
               "rewiring.csv": pd.DataFrame(diagnostics).assign(dataset=dataset),
               "tuning.csv": pd.DataFrame(tuning).assign(dataset=dataset),
               "coefficients.csv.gz": pd.concat(coefficients, ignore_index=True)}
    receipt = dict(dataset=dataset, n_pairs=n_pairs, primary_seed=primary_seed, n_hidden=len(hidden),
                   strengths=strengths.tolist(), rewire_seeds=seeds, no_graph_replay_max_error=replay,
                   input_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in
                                 [path, input_dir/"marker-design.csv", archive]}, output_sha256={})
    with TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        for suffix, frame in results.items():
            name = dataset+"-"+suffix
            options = {"compression":{"method":"gzip","mtime":0}} if name.endswith(".gz") else {}
            frame.to_csv(stage/name, index=False, float_format="%.12g", **options)
            receipt["output_sha256"][name] = sha256((stage/name).read_bytes()).hexdigest()
        manifest = dataset+"-receipt.json"
        (stage/manifest).write_text(json.dumps(receipt, indent=2)+"\n")
        for name in [*receipt["output_sha256"], manifest]:
            (stage/name).replace(output/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--dataset", choices=["norman", "wessels"], required=True)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    fit_graph(args.root, args.dataset, args.output_dir or args.root/"results/cross_panel_graph")
