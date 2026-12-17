import numpy as np
import pandas as pd

from .development_ridge_path import PENALTIES
from .ensemble_display import PRIMARY_PROGRAMS
from .ensemble_parent_features import ensemble_parent_features
from .graph_fold_paths import GRAPH_PATHS, graph_fold_paths


def fit_graph_forecasts(arrays, reference, include_parents=True, *, programs=PRIMARY_PROGRAMS,
                        fold_sizes=(21, 21, 21, 21, 20)):
    """Nest graph construction and penalty selection within each pair fold and parent holdout."""
    panels = list(programs)
    scales = reference.groupby("panel_id").scale.first().loc[panels].to_numpy()
    if reference.groupby("panel_id").scale.nunique().ne(1).any() or np.any(scales <= 0):
        raise ValueError("The original single-response scales must be fixed and positive.")
    targets = pd.Index(arrays["targets"])
    a, b = (targets.get_indexer(arrays[name]) for name in ("target_a", "target_b"))
    if min(a.min(), b.min()) < 0:
        raise ValueError("A parent single is missing.")
    singles = arrays["singles"] / scales
    features = ensemble_parent_features(singles[a], singles[b])
    measured, draws = arrays["doubles"], arrays["double_draws"]
    addition = features[:, :, 0]
    residual = measured / scales - addition
    folds = arrays["folds"]
    cohort = pd.DataFrame({k: arrays[k] for k in ("target_a", "target_b")}).assign(development_fold=folds)
    if (cohort.duplicated(["target_a", "target_b"]).any() or (a >= b).any()
            or cohort.groupby("development_fold").size().to_dict() != dict(enumerate(fold_sizes, 1))):
        raise ValueError("Use the frozen canonical pair inventory and fold sizes.")
    splits = [(f"fold_{i}", folds == i) for i in range(1, 6)]
    if include_parents:
        splits += [(targets[j], (a == j) | (b == j)) for j in np.unique(np.r_[a, b])]
    predictions, tuning, neighbors = [], [], []
    for name, held in splits:
        train = ~held
        losses = np.zeros((len(PENALTIES), 4, len(GRAPH_PATHS)))
        for fold in np.unique(folds[train]):
            valid = train & (folds == fold)
            paths, edges = graph_fold_paths(features, residual, measured, draws, train & ~valid, valid, panels)
            losses += np.abs(paths - residual[None, valid, :, None]).sum(axis=1)
            neighbors.extend({**row, "holdout": name, "inner_fold": fold} for row in edges)
        losses /= train.sum()
        selected = losses.argmin(axis=0)
        paths, edges = graph_fold_paths(features, residual, measured, draws, train, held, panels)
        neighbors.extend({**row, "holdout": name, "inner_fold": 0} for row in edges)
        for j, panel in enumerate(panels):
            out = cohort.loc[held].copy()
            out["panel_id"] = panel
            out["holdout"] = name
            out["scale"] = scales[j]
            out["observed_shift"] = measured[held, j]
            out["addition"] = scales[j] * addition[held, j]
            for k, method in enumerate(GRAPH_PATHS):
                penalty = selected[j, k]
                out[method] = out.addition + scales[j] * paths[penalty, :, j, k]
                tuning.append({"holdout": name, "panel_id": panel, "model": method,
                               "penalty": PENALTIES[penalty], "training_pairs": int(train.sum()),
                               **{f"inner_mae_{v:g}": losses[l, j, k] for l, v in enumerate(PENALTIES)}})
            predictions.append(out)
    forecasts = pd.concat(predictions, ignore_index=True)
    main = forecasts.holdout.str.startswith("fold_")
    return {"predictions": forecasts.loc[main].drop(columns="holdout").reset_index(drop=True),
            "parent-holdouts": forecasts.loc[~main].reset_index(drop=True),
            "neighbors": pd.DataFrame(neighbors), "tuning": pd.DataFrame(tuning)}
