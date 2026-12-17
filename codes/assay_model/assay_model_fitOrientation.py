from itertools import combinations

import numpy as np

from ..family_models.feature_block import feature_block
from ..family_models.inner_weight_terms import inner_weight_terms
from ..family_models.scope_predictions import scope_predictions
from .rank_one_slopes import rank_one_slopes


def fit_orientation(base, extra, target, folds, select_assay, fit_rank_one):
    """Fit pair-honest forecasts and inner assay-selection losses for one center-to-truth orientation."""
    levels = sorted(set(folds))
    cache = {}
    # Inner ensemble forecasts for panel selection need fresh weights fitted without two validation folds.
    sizes = [1, 2, 3] if select_assay else [1, 2]
    for size in sizes:
        for omitted in combinations(levels, size):
            held = np.isin(folds, omitted)
            fit = scope_predictions(base, extra, target, ~held, held)
            cache[omitted] = fit
            if fit_rank_one and size <= 2:
                train_x = feature_block(base[0, ~held], extra[0, ~held])
                valid_x = feature_block(base[0, held], extra[0, held])
                params = fit["params"]
                slopes = rank_one_slopes(train_x, target[~held]-base[0, ~held, :, 0], params)
                mean, divisor, intercept, _ = params
                fit["q_rank1"] = intercept + np.einsum("npd,pd->np", (valid_x-mean)/divisor, slopes)
    outer = {key: np.empty_like(target) for key in ["ridge", "ensemble", "ridge_rank1"]}
    inner_errors = {}
    for held_fold in levels:
        full = cache[(held_fold,)]
        idx = full["rows"]
        w = inner_weight_terms(held_fold, folds, cache, base, target).repeatability_weight.to_numpy()
        addition = base[0, idx, :, 0]
        outer["ridge"][idx] = addition + full["q"]
        outer["ensemble"][idx] = addition + w*full["q"]
        outer["ridge_rank1"][idx] = addition + full.get("q_rank1", full["q"])
        if not select_assay:
            continue
        # Fold zero excludes the entire outer holdout from both the inner validation and its weight fit.
        reduced_folds = np.where(folds == held_fold, 0, folds)
        weight_cache = {tuple(k for k in omitted if k != held_fold): value for omitted, value in cache.items()
                        if len(omitted) == 3 and held_fold in omitted}
        errors = {key: np.zeros(target.shape[1], dtype=float) for key in outer}
        for inner in levels:
            if held_fold == inner:
                continue
            fit = cache[tuple(sorted((held_fold, inner)))]
            keep = folds[fit["rows"]] == inner
            rows = fit["rows"][keep]
            residual = target[rows] - base[0, rows, :, 0]
            wi = inner_weight_terms(inner, reduced_folds, weight_cache, base, target).repeatability_weight.to_numpy()
            candidates = {"ridge": fit["q"][keep], "ensemble": wi*fit["q"][keep],
                          "ridge_rank1": fit.get("q_rank1", fit["q"])[keep]}
            for name, prediction in candidates.items():
                errors[name] += np.abs(residual-prediction).sum(axis=0)
        inner_errors[held_fold] = {name: total/(folds != held_fold).sum() for name, total in errors.items()}
    return outer, inner_errors
