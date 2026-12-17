import numpy as np

from ..fit_ridge_fold import RIDGE_PENALTY


def budget_predictions(features, support_truth, anchors, support, held):
    """Fit separate residual ridges for both anchors using only the named calibration pairs' outcomes."""
    if (len(np.unique(support)) != len(support) or np.intersect1d(support, held).size
            or support_truth.shape != (features.shape[0], len(support), features.shape[2])):
        raise ValueError("Local labels must correspond exclusively to distinct calibration pairs.")
    start = anchors[:, held]
    if not len(support):
        return start.copy()

    # Batch the two disjoint cell views and the 30 programs; solve both anchor residuals together.
    x = features[:, support].transpose(0, 2, 1, 3)
    residual = (support_truth[..., None] - anchors[:, support]).transpose(0, 2, 1, 3)
    intercept = residual.mean(axis=2, keepdims=True)
    center = x.mean(axis=2, keepdims=True)
    xc = x - center
    xt = xc.swapaxes(-1, -2)
    n = len(support)
    gram = xt @ xc / n + RIDGE_PENALTY * np.eye(x.shape[-1])
    slopes = np.linalg.solve(gram, xt @ (residual - intercept) / n)
    held_x = features[:, held].transpose(0, 2, 1, 3)
    correction = intercept + (held_x - center) @ slopes
    return start + correction.transpose(0, 2, 1, 3)
