import numpy as np


def max_statistic(draw_means):
    """Standardize each program across assignments and compare its observed gain with joint random maxima."""
    errors = np.asarray(draw_means, dtype=float)
    if errors.ndim != 2 or min(errors.shape) < 2 or not np.isfinite(errors).all():
        raise ValueError("Expected finite mean errors for at least two assignments and programs.")
    variable = np.ptp(errors, axis=0) > 0
    z = np.zeros_like(errors)
    if np.any(variable):
        varied = errors[:, variable]
        z[:, variable] = (varied.mean(axis=0) - varied) / varied.std(axis=0, ddof=1)
    maxima = z[1:].max(axis=1)
    exceedances = (maxima[:, None] >= z[0]).sum(axis=0)
    probabilities = (1 + exceedances) / len(errors)
    return z[0], exceedances, probabilities
