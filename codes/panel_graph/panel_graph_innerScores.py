import numpy as np


def inner_scores(fit, full_features, target, rows):
    """Sum absolute held-out standardized ridge errors across pairs and programs for every graph and strength."""
    center, divisor, intercept, slopes = fit
    x = full_features[rows]
    normalized = (x - center) / divisor
    corrections = np.einsum("npd,glpd->glnp", normalized, slopes)
    error = corrections + intercept + x[:, :, 0] - target[rows]
    return np.abs(error).sum(axis=(-1, -2))
