import numpy as np

from .development_ridge_path import PENALTIES, development_ridge_path
from .ensemble_parent_features import ensemble_parent_features
from .fit_ridge_fold import RIDGE_PENALTY, fit_ridge_fold


def registry_forecast_errors(scores, doubles, parent_a, parent_b, folds):
    """Evaluate the fixed four forecasts for one exploratory program and return pair-level losses."""
    scale = max(0.05, np.sqrt(np.mean(scores[0] ** 2)))
    x = ensemble_parent_features(scores[:, parent_a].T / scale, scores[:, parent_b].T / scale)
    observed = doubles / scale
    full = x[:, 0]
    halves = x[:, 1:]
    sums = halves[:, :, 0]
    other = sums.reshape(len(sums), 10, 2)[:, :, ::-1].reshape(sums.shape)
    targets = observed[:, None, None] - np.stack([sums, other], axis=2)
    residual = observed - full[:, 0]
    losses = {"addition": np.abs(residual)}
    correction = np.full((len(folds), 3), np.nan)
    for fold in range(1, 6):
        held = folds == fold
        correction[held, 0], _ = fit_ridge_fold(full[~held], residual[~held], full[held])
        path = development_ridge_path(halves, targets, ~held, full[held])
        correction[held, 1:] = path[PENALTIES.index(RIDGE_PENALTY)]
    if not np.isfinite(correction).all():
        raise ValueError("Missing held-out forecast in the registry comparison.")
    for i, model in enumerate(("ridge", "same", "opposite")):
        losses[model] = np.abs(residual - correction[:, i])
    return scale, losses
