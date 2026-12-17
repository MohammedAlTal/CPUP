import numpy as np
from scipy.stats import rankdata


def error_cross(views):
    """Return the mean within-view rank network and the symmetrized cross-view rank covariance."""
    if views.ndim != 3 or len(views)!=2 or not np.isfinite(views).all():
        raise ValueError("Use two complete aligned views.")
    z = rankdata(views,axis=1)
    z -= z.mean(axis=1,keepdims=True)
    scale = np.linalg.norm(z,axis=1,keepdims=True)
    if not (scale>0).all():
        raise ValueError("A constant program cannot be ranked.")
    a,b = z/scale
    cross = a.T @ b
    return (a.T @ a + b.T @ b)/2, (cross + cross.T)/2
