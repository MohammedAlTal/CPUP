from itertools import combinations

import numpy as np
import pandas as pd

from .label_large_events import MODELS


def model_errors(predictions, labels):
    """Average errors by pair and contrast models using whole-pair bootstrap and parent omissions."""
    keys = ["role", "development_fold", "pair_id", "target_a", "target_b"]
    absolute = predictions[list(MODELS)].sub(predictions.observed, axis=0).abs()
    absolute = pd.concat([predictions[[*keys, "program_id"]], absolute], axis=1)
    long = absolute.melt(id_vars=[*keys, "program_id"], var_name="model", value_name="error")
    pairs = long.groupby([*keys, "model"], as_index=False).agg(mae=("error", "mean"), n_programs=("program_id", "size"))
    summaries = {}
    for name, group_by in [("overall", ["role", "model"]), ("fold", ["role", "development_fold", "model"])]:
        grouped = pairs.groupby(group_by, as_index=False)
        if (grouped.n_programs.nunique().n_programs != 1).any():
            raise ValueError("Missing predictions in a role or fold.")
        summaries[name + "-errors.csv"] = grouped.agg(n_pairs=("pair_id", "size"), n_programs=("n_programs", "first"),
                                                       n_pair_programs=("n_programs", "sum"), mae=("mae", "mean"))
    contrasts = []
    for role, rows in pairs.groupby("role"):
        matrix = rows.pivot(index=["pair_id", "target_a", "target_b"], columns="model", values="mae").sort_index()
        if matrix.isna().any().any():
            raise ValueError("Every model must have the same paired observations.")
        draws = np.random.default_rng(4480).integers(0, len(matrix), (10000, len(matrix)))
        target_names = matrix.index.to_frame(index=False)[["target_a", "target_b"]]
        parents = np.unique(target_names.to_numpy().ravel())
        for reference, candidate in combinations(MODELS, 2):
            diff = (matrix[candidate] - matrix[reference]).to_numpy()
            lo, hi = np.quantile(diff[draws].mean(axis=1), [.025, .975])
            omissions = [diff[~target_names.eq(parent).any(axis=1).to_numpy()].mean() for parent in parents]
            contrasts.append({"role": role, "reference": reference, "candidate": candidate, "n_pairs": len(matrix),
                              "delta_mae": diff.mean(), "ci_low": lo, "ci_high": hi,
                              "n_pairs_improved": int((diff < 0).sum()), "n_pairs_worsened": int((diff > 0).sum()),
                              "parent_omit_delta_min": min(omissions), "parent_omit_delta_max": max(omissions)})
    summaries["paired-contrasts.csv"] = pd.DataFrame(contrasts)
    severity = labels[["program_id", "pair_id", "observed_direction"]].copy()
    severity["magnitude"] = np.where(severity.observed_direction.ne("ordinary"), "large", "other")
    group = ["role", "magnitude", "model"]
    long = long.merge(severity, on=["program_id", "pair_id"], validate="many_to_one")
    by_pair = long.groupby([*group, "pair_id"], as_index=False).agg(mae=("error", "mean"), n=("error", "size"))
    summaries["severity-errors.csv"] = by_pair.groupby(group, as_index=False).agg(
        n_pairs=("pair_id", "size"), n_pair_programs=("n", "sum"), mae=("mae", "mean"))
    return summaries
