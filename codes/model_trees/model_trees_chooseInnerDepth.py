import numpy as np
import pandas as pd

from .fit_residual_tree import fit_residual_tree


def choose_inner_depth(training):
    """Predict each inner fold from the other three and choose one depth across all primary programs."""
    primary = training.loc[training.role.eq("primary")]
    fold_ids = sorted(primary.development_fold.unique())
    if len(fold_ids) != 4 or len(primary) != primary.pair_id.nunique() * primary.program_id.nunique():
        raise ValueError("Depth selection requires the four outer-training folds and complete primary programs.")
    results = []
    for held in fold_ids:
        for depth in (1, 2):
            losses = []
            for _, group in primary.groupby("program_id", sort=True):
                x = group[["sum", "absolute_difference"]].to_numpy()
                y = group.observed.to_numpy()
                hold = group.development_fold.to_numpy() == held
                _, forecast, _, _ = fit_residual_tree(x[~hold], y[~hold], x[hold], depth)
                losses.append(np.abs(y[hold] - forecast))
            errors = np.stack(losses)
            results.append({"inner_fold": held, "inner_train_folds": "|".join(str(f) for f in fold_ids if f != held),
                            "depth": depth, "validation_pairs": errors.shape[1], "primary_programs": errors.shape[0],
                            "mae": errors.mean(axis=0).mean()})
    scores = pd.DataFrame(results)
    pooled = scores.assign(loss_sum=scores.mae * scores.validation_pairs).groupby("depth")
    mean = pooled.loss_sum.sum() / pooled.validation_pairs.sum()
    chosen = 2 if mean.loc[2] < mean.loc[1] - 1e-12 else 1
    return chosen, scores, {"depth_1_mae": mean.loc[1], "depth_2_mae": mean.loc[2]}
