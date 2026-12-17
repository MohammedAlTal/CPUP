import numpy as np

from ..fit_ridge_fold import RIDGE_PENALTY


def ridge_coefficients(features, residuals):
    """Fit the frozen ridge correction independently for all output programs in one batch."""
    if features.shape[:2] != residuals.shape or len(features) < 2:
        raise ValueError("A residual is required for each training pair and program.")
    center = features.mean(axis=0)
    spread = features.std(axis=0)
    flat = np.ptp(features, axis=0) == 0
    center[flat] = features[0][flat]
    divisor = np.where((spread == 0) | flat, 1., spread)
    z = ((features - center) / divisor).transpose(1, 0, 2)
    intercept = residuals.mean(axis=0)
    design = z.transpose(0, 2, 1)
    gram = design @ z / len(features)
    rhs = design @ (residuals - intercept).T[:, :, None] / len(features)
    slopes = np.linalg.solve(gram + RIDGE_PENALTY * np.eye(z.shape[2]), rhs)[:, :, 0]
    return center, divisor, intercept, slopes
