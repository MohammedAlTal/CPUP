from itertools import combinations

import numpy as np
import pandas as pd

from ..ensemble_parent_features import ensemble_parent_features
from .fit_parent_components import fit_parent_components
from .inner_weight_terms import inner_weight_terms
from .scope_predictions import scope_predictions


def forecast_group(dataset, task, family, ids, full, halves, observed, pairs, parents, folds, family_inputs=None):
    """Cross-fit ridge and ensemble weights on this family, then freeze any prediction-only test rows."""
    full = np.asarray(full, dtype=float)
    halves = np.asarray(halves, dtype=float)
    if (halves.shape != (10, 2, *full.shape) or len(ids) != full.shape[1]
            or len(set(ids)) != len(ids) or not np.isfinite(full).all() or not np.isfinite(halves).all()
            or observed.shape != ((folds > 0).sum(), len(ids)) or not np.isfinite(observed).all()):
        raise ValueError(f"Incomplete {dataset} {task} {family} program measurements.")
    scale = np.maximum(.05, np.sqrt((full**2).mean(axis=0)))
    normalized = np.concatenate((full[None], halves.reshape(-1, *full.shape)), axis=0) / scale
    pa, pb = parents
    base = ensemble_parent_features(normalized[:, pa], normalized[:, pb])
    target = np.full((len(folds), len(ids)), np.nan)
    target[folds > 0] = observed / scale
    folds_available = sorted(set(folds[folds > 0]))
    if folds_available != [1, 2, 3, 4, 5]:
        raise ValueError("Expected the five frozen development pair folds.")
    subsets = [*combinations(folds_available, 2), *[(f,) for f in folds_available]]
    outer_scopes = folds_available.copy()
    if np.any(folds == 0):
        subsets.append(())
        outer_scopes.append(0)
    cache, projections = {}, {}
    feature_names = ["sum", "abs_difference", "product"]
    if family_inputs is not None:
        feature_names += [f"pc{i}_{term}" for i in range(1,4) for term in ("sum","abs_difference","product")]
    for omitted in subsets:
        train = (folds > 0) & ~np.isin(folds, omitted)
        held = np.isin(folds, omitted) if omitted else (folds == 0)
        extra = None
        if family_inputs is not None:
            train_parents = np.unique(np.concatenate((pa[train], pb[train])))
            extra, projection = fit_parent_components(*family_inputs, train_parents, pa, pb)
            prefix = family + "__omit_" + ("_".join(map(str, omitted)) if omitted else "none") + "__"
            projections.update({prefix + k: v for k, v in projection.items()})
        cache[omitted] = scope_predictions(base, extra, target, train, held)
    frames, fits = [], []
    for outer in outer_scopes:
        fit = cache[(outer,) if outer else ()]
        idx = fit["rows"]
        weights = inner_weight_terms(outer, folds, cache, base, target)
        weights["panel_id"] = ids
        weights = weights.assign(dataset=dataset, family=family, task=task, outer_fold=outer, scale=scale,
                                 v1_calibration_slope=fit["v1_slope"])
        center, divisor, intercept, slopes = fit["params"]
        weights["ridge_intercept"] = intercept
        for k, feature in enumerate(feature_names):
            weights[f"mean_{feature}"] = center[:, k]
            weights[f"divisor_{feature}"] = divisor[:, k]
            weights[f"coefficient_{feature}"] = slopes[:, k]
        sum_center, sum_divisor, sum_intercept, sum_slope = fit["sum_params"]
        weights["sum_intercept"] = sum_intercept
        weights["sum_coefficient"] = sum_slope[:, 0]
        fits.append(weights)
        add = base[0, idx, :, 0] * scale
        delta = fit["q"] * scale
        out = {"target_a": np.repeat(pairs[0][idx], len(ids)), "target_b": np.repeat(pairs[1][idx], len(ids)),
               "panel_id": np.tile(ids, len(idx)), "scale": np.tile(scale, len(idx)),
               "addition": add.ravel(), "calibrated_sum": (fit["calibrated_sum"] * scale).ravel(),
               "v1_calibrated_addition": (add * fit["v1_slope"]).ravel(), "ridge": (add + delta).ravel(),
               "ordinary_ensemble": (add + delta * weights.program_weight.to_numpy()).ravel(),
               "ensemble": (add + delta * weights.repeatability_weight.to_numpy()).ravel()}
        if outer:
            out["observed"] = (target[idx] * scale).ravel()
        frames.append(pd.DataFrame(out).assign(dataset=dataset, family=family, task=task, development_fold=outer))
    return frames, fits, projections
