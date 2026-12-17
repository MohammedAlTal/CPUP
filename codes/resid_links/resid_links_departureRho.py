import numpy as np
from scipy.stats import rankdata


def departure_rho(x, y=None):
    """Compute all column-wise Spearman correlations, optionally across different readouts."""
    if y is not None and x.shape[0] != y.shape[0]:
        raise ValueError("Unaligned pair measurements.")
    a = rankdata(x,axis=0)
    b = a if y is None else rankdata(y,axis=0)
    a = a-a.mean(0)
    b = b-b.mean(0)
    scale = np.outer(np.linalg.norm(a,axis=0),np.linalg.norm(b,axis=0))
    if not np.all(scale > 0):
        raise ValueError("A constant column cannot define a rank correlation.")
    return (a.T @ b)/scale
