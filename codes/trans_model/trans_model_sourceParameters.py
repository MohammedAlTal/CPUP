import numpy as np

from ..family_models.feature_block import feature_block
from ..family_models.inner_weight_terms import inner_weight_terms
from ..family_models.ridge_coefficients import ridge_coefficients
from ..family_models.scope_predictions import scope_predictions


def source_parameters(base, components, outcome, folds):
    """Learn all regression coefficients on the source screen and ensemble weights from five source-only held folds."""
    all_features = feature_block(base[0], components[0])
    residual = outcome - base[0, :, :, 0]
    params = ridge_coefficients(all_features, residual)
    calibrated = ridge_coefficients(all_features[:, :, :1], residual)
    cache = {}
    crossfit = np.empty_like(residual)
    for fold in range(1, 6):
        test = folds == fold
        fit = scope_predictions(base, components, outcome, ~test, test)
        cache[(fold,)] = fit
        crossfit[test] = base[0, test, :, 0] + fit["q"]
    weights = inner_weight_terms(0, folds, cache, base, outcome)
    return params, calibrated, weights, crossfit
