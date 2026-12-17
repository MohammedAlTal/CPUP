import numpy as np

from .variance_ridge_forecast import variance_ridge_forecast


VARIANCE_FLOOR = 0.01
PRECISION_CAP = 5.0


def variance_training_weights(x, y, draws, double_var, folds):
    """Estimate precision from cross-fitted residuals and both sources of measurement noise."""
    forecast = np.empty(len(y))
    parent_var = np.empty(len(y))
    for fold in np.unique(folds):
        held = folds == fold
        forecast[held], parent_var[held] = variance_ridge_forecast(
            x[~held], y[~held], x[held], draws[held]
        )
    measurement = parent_var + double_var
    remaining = max(VARIANCE_FLOOR, np.mean((y - forecast) ** 2 - measurement))
    precision = 1 / (remaining + measurement)
    clipped = np.minimum(precision, PRECISION_CAP * np.median(precision))
    return clipped / clipped.mean(), remaining
