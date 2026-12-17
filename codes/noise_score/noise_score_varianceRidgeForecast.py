import numpy as np

from .fit_ridge_fold import RIDGE_PENALTY, fit_ridge_fold


def variance_ridge_forecast(x, y, held_x, held_draws, weights=None):
    """Fit a ridge correction and propagate parent draws through the full fitted forecast."""
    residual = y - x[:, 0]
    evaluation = np.concatenate([held_x, held_draws.reshape(-1, x.shape[1])])
    if weights is None:
        correction, _ = fit_ridge_fold(x, residual, evaluation)
    else:
        # Preserve the v1 training transform and allow the weighted intercept to move.
        center = x.mean(axis=0)
        spread = np.where(np.ptp(x, axis=0) == 0, 1.0, x.std(axis=0))
        z = (x - center) / spread
        design = np.column_stack([np.ones(len(z)), z])
        weighted = design.T * (weights / weights.sum())
        penalty = np.diag([0.0, *([RIDGE_PENALTY] * x.shape[1])])
        coef = np.linalg.solve(weighted @ design + penalty, weighted @ residual)
        correction = coef[0] + ((evaluation - center) / spread) @ coef[1:]
    predicted = evaluation[:, 0] + correction
    draws = predicted[len(held_x):].reshape(held_draws.shape[:2])
    return predicted[:len(held_x)], draws.var(axis=1, ddof=1)
