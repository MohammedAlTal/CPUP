import numpy as np
import pandas as pd

from ..family_models.inner_weight_terms import inner_weight_terms
from ..family_models.scope_predictions import scope_predictions


def held_predictions(base, common, measured, target, scale, folds, subsets, projections, features):
    """Fit each pair fold and its nested weights; retain one held-out forecast per pair and endpoint."""
    cache = {}
    for omitted in subsets:
        held = np.isin(folds, omitted)
        blocks = [common]
        if projections is not None:
            blocks.append(projections[omitted])
        if measured is not None:
            # Both single-cell halves see the same measured center for a given assay direction.
            blocks.append(np.broadcast_to(measured, (len(base), *measured.shape)))
        extra = blocks[0] if len(blocks) == 1 else np.concatenate(blocks, axis=-1)
        cache[omitted] = scope_predictions(base, extra, target, ~held, held)

    forecasts = {name: np.empty_like(target) for name in ["ridge", "ensemble", "ordinary", "calibrated_sum"]}
    parameters = []
    for fold in np.unique(folds):
        fit = cache[(fold,)]
        rows = fit["rows"]
        weights = inner_weight_terms(fold, folds, cache, base, target)
        add = base[0, rows, :, 0]
        q = fit["q"]
        forecasts["ridge"][rows] = (add + q) * scale
        forecasts["ensemble"][rows] = (add + weights.repeatability_weight.to_numpy() * q) * scale
        forecasts["ordinary"][rows] = (add + weights.program_weight.to_numpy() * q) * scale
        forecasts["calibrated_sum"][rows] = fit["calibrated_sum"] * scale
        means, divisor, intercept, slopes = fit["params"]
        params = pd.DataFrame(slopes, columns=["beta_" + col for col in features])
        for j, feature in enumerate(features):
            params["mean_" + feature] = means[:, j]
            params["divisor_" + feature] = divisor[:, j]
        params["intercept"] = intercept
        params["ridge_weight"] = weights.repeatability_weight
        params["ordinary_weight"] = weights.program_weight
        params["pooling_strength"] = weights.pooling_strength
        params["outer_fold"] = fold
        parameters.append(params)
    return forecasts, pd.concat(parameters, ignore_index=True)
