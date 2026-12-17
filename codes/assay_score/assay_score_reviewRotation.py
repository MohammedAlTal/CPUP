"""Review rotated assays on the two frozen development screens."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from .group_losses import group_losses
from .panel_comparisons import panel_comparisons
from .sensitivity_gains import sensitivity_gains
from .validate_rotation import validate_rotation


def review_rotation(root, models, output):
    """Validate registered forecasts, rank all assays, evaluate nested choices and summarize the sensitivity fits."""
    register = pd.read_csv(root / "results/rotation_inputs/assay-markers.csv")
    assays = register.panel.unique().tolist()
    counts = register.groupby(["panel", "score_index"]).stable_gene_id.nunique().unstack()
    if (len(assays) != 7 or register.stable_gene_id.nunique() != 91 or not counts[0].eq(9).all()
            or not counts[1].eq(4).all()):
        raise ValueError("Expected seven disjoint 9+4 marker assays.")
    pieces = {}
    for dataset in ("norman", "wessels"):
        data = pd.read_csv(models / (dataset + "-predictions.csv.gz"))
        replay = validate_rotation(data, root, dataset, assays)
        selection = pd.read_csv(models / (dataset + "-selection.csv"))
        inner = pd.read_csv(models / (dataset + "-inner-losses.csv"))
        scope = ["outer_fold", "endpoint_group", "model"]
        minima = inner.sort_values([*scope, "inner_mae", "assay"]).drop_duplicates(scope).set_index(scope).sort_index()
        selected = selection.set_index(scope).sort_index()
        pd.testing.assert_index_equal(minima.index, selected.index)
        np.testing.assert_array_equal(minima.assay, selected.chosen_assay)
        losses = group_losses(data)
        n = losses.pair_id.nunique()
        weights = np.random.default_rng(4480).multinomial(n, np.full(n, 1/n), size=4000)
        grid, contrasts, leaders, policy, sensitivity = [], [], [], [], []
        with threadpool_limits(limits=1):
            for group, frame in losses.groupby("endpoint_group"):
                for model in ["ridge", "ensemble"]:
                    choice = selection.loc[selection.endpoint_group.eq(group) & selection.model.eq(model)]
                    overall = selection.loc[selection.endpoint_group.eq("All hidden programs") & selection.model.eq(model)]
                    reported, gaps, leader, decisions = panel_comparisons(frame, weights, group, model, choice, overall)
                    grid.extend(reported)
                    contrasts.extend(gaps)
                    leaders.append(leader)
                    policy.extend(decisions)
                sensitivity.extend(sensitivity_gains(frame, group, weights))
        rows = {"assay-group-gains": pd.DataFrame(grid), "group-leaders": pd.DataFrame(leaders),
                "pairwise-assays": pd.DataFrame(contrasts), "training-selected-forecasts": pd.DataFrame(policy),
                "sensitivity": pd.DataFrame(sensitivity), "baseline-replay": replay, "pair-group-losses": losses}
        for name, table in rows.items():
            pieces.setdefault(name, []).append(table.assign(dataset=dataset))
    output.mkdir(parents=True, exist_ok=True)
    for name, tables in pieces.items():
        path = output / (name + (".csv.gz" if name == "pair-group-losses" else ".csv"))
        opts = {"compression": {"method": "gzip", "mtime": 0}} if path.suffix == ".gz" else {}
        pd.concat(tables, ignore_index=True).to_csv(path, index=False, float_format="%.12g", **opts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--model-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_rotation(args.root, args.model_dir or args.root / "results/rotation_models",
                    args.output_dir or args.root / "results/rotation_review")
