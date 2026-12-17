import numpy as np


def recovery_bounds(margins, weights):
    """Construct simultaneous one-sided 95% lower bounds across a fixed budget grid."""
    center = margins.mean(axis=0)
    boot = weights @ margins
    spread = boot.std(axis=0, ddof=1)
    variable = spread > 1e-12
    multiplier = 0.0
    if variable.any():
        errors = (boot[:, variable] - center[variable]) / spread[variable]
        multiplier = max(0.0, np.quantile(errors.max(axis=1), 0.95))
    return center - multiplier * np.where(variable, spread, 0.0)
