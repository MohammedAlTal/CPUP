from itertools import combinations

import numpy as np
import pandas as pd

from .ablation_folds import MODEL_COLUMNS


def ablation_metrics(predictions, seed=4480, bootstrap_draws=10000):
    """Summarize OOF losses by endpoint and role, with pair bootstrap and parent-omission contrasts."""
    data = predictions.copy()
    data["square_error"] = (data.predicted - data.observed) ** 2
    data["native_abs_error"] = data.abs_error * data.scale
    programs = data.groupby(["role", "program_id", "endpoint_label", "model"], as_index=False).agg(
        pairs=("pair_id", "nunique"), scale=("scale", "first"), mae=("abs_error", "mean"),
        mse=("square_error", "mean"), native_mae=("native_abs_error", "mean"))
    programs["rmse"] = np.sqrt(programs.pop("mse"))
    pair_keys = ["role", "pair_id", "target_a", "target_b", "development_fold", "model"]
    by_pair = data.groupby(pair_keys, as_index=False).agg(mae=("abs_error", "mean"), mse=("square_error", "mean"),
                                                        programs=("program_id", "size"))
    model_scores = by_pair.groupby(["role", "model"], as_index=False).agg(
        programs=("programs", "first"), pairs=("pair_id", "size"), mae=("mae", "mean"), mse=("mse", "mean"))
    model_scores["rmse"] = np.sqrt(model_scores.pop("mse"))
    contrasts, omissions = [], []
    for role, group in by_pair.groupby("role"):
        if group.programs.nunique() != 1:
            raise ValueError("Within-role summaries require complete pair-by-endpoint rectangles.")
        matrix = group.pivot(index=["pair_id", "target_a", "target_b"], columns="model", values="mae").sort_index()
        if matrix.isna().any().any():
            raise ValueError("Every pair must have a prediction from every model.")
        targets = matrix.index.to_frame(index=False)[["target_a", "target_b"]]
        unique_parents = sorted(set(targets.target_a) | set(targets.target_b))
        draws = np.random.default_rng(seed).integers(0, len(matrix), (bootstrap_draws, len(matrix)))
        for reference, candidate in combinations(["addition", *MODEL_COLUMNS], 2):
            difference = (matrix[candidate] - matrix[reference]).to_numpy()
            lo, hi = np.quantile(difference[draws].mean(axis=1), [.025, .975])
            delta = float(difference.mean())
            contrasts.append({"role": role, "reference": reference, "candidate": candidate,
                              "delta_mae": delta, "ci_low": lo, "ci_high": hi,
                              "relative_change_pct": 100 * delta / matrix[reference].mean(),
                              "pairs_favoring_candidate": int(np.sum(difference < 0)),
                              "pairs_favoring_reference": int(np.sum(difference > 0)), "pairs": len(difference)})
            for parent in unique_parents:
                keep = ~targets.eq(parent).any(axis=1).to_numpy()
                omissions.append({"role": role, "reference": reference, "candidate": candidate, "omitted_target": parent,
                                  "remaining_pairs": int(keep.sum()), "delta_mae": difference[keep].mean()})
    return {"model-metrics.csv": model_scores, "program-metrics.csv": programs, "pair-errors.csv": by_pair,
            "paired-contrasts.csv": pd.DataFrame(contrasts), "parent-omission.csv": pd.DataFrame(omissions)}
