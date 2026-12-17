import numpy as np


PENALTIES = (10.0, 1.0, 0.1, 0.01)


def development_ridge_path(features, residuals, train, heldout_features):
    """Fit all penalties and residual columns on training pairs with equal weight per pair."""
    width = features.shape[-1]
    x = features[train].reshape(-1, width)
    y = residuals[train].reshape(-1, residuals.shape[-1])
    center = x.mean(axis=0)
    spread = x.std(axis=0)
    constant = np.ptp(x, axis=0) == 0
    center[constant] = x[0, constant]
    spread[constant] = 1
    z = (x - center) / spread
    intercept = y.mean(axis=0)
    gram = z.T @ z / len(x)
    rhs = z.T @ (y - intercept) / len(x)
    penalties = np.asarray(PENALTIES)[:, None, None]
    slopes = np.linalg.solve(gram + penalties * np.eye(width), rhs[None, :, :])
    return intercept + ((heldout_features - center) / spread) @ slopes
