import numpy as np
from scipy.optimize import nnls

from .variance_ridge_forecast import variance_ridge_forecast
from .variance_training_weights import VARIANCE_FLOOR, variance_training_weights


PLANNED_DEPTH = 250
DEPTH_CHECKS = (100, PLANNED_DEPTH, 500)


def fit_variance_fold(x, y, draws, double_var, depth, folds, held_x, held_draws):
    """Cross-fit dispersion on training pairs and forecast using only held-out parent information."""
    fixed_error = np.empty(len(y))
    variable_error = np.empty(len(y))
    parent_var = np.empty(len(y))
    for fold in np.unique(folds):
        valid = folds == fold
        train = ~valid
        weights, _ = variance_training_weights(x[train], y[train], draws[train], double_var[train], folds[train])
        fixed, _ = variance_ridge_forecast(x[train], y[train], x[valid], draws[valid])
        variable, parent_var[valid] = variance_ridge_forecast(x[train], y[train], x[valid], draws[valid], weights)
        fixed_error[valid] = y[valid] - fixed
        variable_error[valid] = y[valid] - variable

    fixed_variance = max(VARIANCE_FLOOR, np.mean(fixed_error ** 2))
    remainder = max(VARIANCE_FLOOR, np.mean(variable_error ** 2 - parent_var - double_var))
    weights, pilot_remainder = variance_training_weights(x, y, draws, double_var, folds)
    fixed, _ = variance_ridge_forecast(x, y, held_x, held_draws)
    variable, propagated = variance_ridge_forecast(x, y, held_x, held_draws, weights)
    # The forecast uses a predeclared sample size. Only training depths enter the curve.
    curve = np.column_stack([np.ones(len(depth)), 1.0 / depth])
    (intercept, slope), _ = nnls(curve, double_var)
    expected_double = intercept + slope / PLANNED_DEPTH
    predictions = {
        "fixed": fixed, "variable": variable, "fixed_variance": fixed_variance,
        "parent_variance": propagated, "planned_double_variance": expected_double,
        "remaining_variance": remainder, "variable_variance": propagated + expected_double + remainder,
    }
    diagnostics = {
        "training_pairs": len(y), "fixed_variance": fixed_variance, "pilot_remaining": pilot_remainder,
        "remaining_variance": remainder, "inner_variable_mse": np.mean(variable_error ** 2),
        "mean_inner_parent_variance": parent_var.mean(), "mean_training_double_variance": double_var.mean(),
        "depth_intercept": intercept, "depth_slope": slope, "weight_min": weights.min(),
        "weight_max": weights.max(), "effective_pairs": weights.sum() ** 2 / (weights @ weights),
    }
    return predictions, diagnostics, weights
