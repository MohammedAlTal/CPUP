import numpy as np
import pandas as pd

from .choose_inner_depth import choose_inner_depth
from .fit_residual_tree import TREE_FEATURES, fit_residual_tree


def nested_predictions(rows):
    """Hold out each complete pair fold, select depth internally and archive every outer prediction and node."""
    original = list(rows.columns)
    rows = rows.sort_values(["program_id", "pair_id"]).assign(
        sum=lambda r: r.parent_a + r.parent_b, absolute_difference=lambda r: (r.parent_a - r.parent_b).abs())
    predictions, selections, scores, fits, nodes = [], [], [], [], []
    for held in sorted(rows.development_fold.unique()):
        outer_train = rows.loc[rows.development_fold.ne(held)]
        depth, inner, summary = choose_inner_depth(outer_train)
        scores.append(inner.assign(outer_fold=held))
        selections.append({"outer_fold": held, "training_pairs": outer_train.pair_id.nunique(),
                           "held_pairs": rows.loc[rows.development_fold.eq(held), "pair_id"].nunique(),
                           "selected_depth": depth, **summary})
        for program, group in rows.groupby("program_id", sort=True):
            train = group.development_fold.ne(held).to_numpy()
            x = group[list(TREE_FEATURES)].to_numpy()
            y = group.observed.to_numpy()
            baseline, forecast, params, tree = fit_residual_tree(x[train], y[train], x[~train], depth)
            info = {"program_id": program, "outer_fold": held, "selected_depth": depth}
            fits.append({**info, "train_pairs": int(train.sum()), "held_pairs": int((~train).sum()),
                         "actual_depth": tree.get_depth(), "leaves": tree.get_n_leaves(), **params})
            structure = tree.tree_
            for index in range(structure.node_count):
                leaf = structure.children_left[index] == -1
                nodes.append({**info, "node": index, "left": structure.children_left[index],
                              "right": structure.children_right[index], "training_pairs": structure.n_node_samples[index],
                              "split_feature": "" if leaf else TREE_FEATURES[structure.feature[index]],
                              "threshold": np.nan if leaf else structure.threshold[index],
                              "mean_extra_correction": structure.value[index].item()})
            predictions.append(group.loc[~train, original].assign(addition=x[~train, 0], calibrated=baseline,
                                                                  nonlinear=forecast, selected_depth=depth))
    forecasts = pd.concat(predictions, ignore_index=True).sort_values(["pair_id", "program_id"], ignore_index=True)
    return {"oof-predictions.csv": forecasts, "depth-selection.csv": pd.DataFrame(selections),
            "inner-scores.csv": pd.concat(scores, ignore_index=True), "outer-fits.csv": pd.DataFrame(fits),
            "outer-tree-nodes.csv": pd.DataFrame(nodes)}
