import numpy as np


def signed_laplacian(adjacency):
    """Form the signed Laplacian with mean weighted degree one, retaining isolated programs."""
    adjacency = np.asarray(adjacency, dtype=float)
    if (adjacency.ndim != 2 or adjacency.shape[0] != adjacency.shape[1]
            or not np.isfinite(adjacency).all() or not np.array_equal(adjacency, adjacency.T)
            or adjacency.diagonal().any()):
        raise ValueError("Expected a symmetric, loop-free finite adjacency.")
    degree = np.abs(adjacency).sum(axis=1)
    if not degree.any():
        return np.zeros_like(adjacency)
    return (np.diag(degree) - adjacency) / degree.mean()
