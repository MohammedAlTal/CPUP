import numpy as np


def benchmark_recall(scores, labels):
    """Follow the published recall envelope, including averaging repeated FDP coordinates."""
    scores = np.asarray(scores).ravel()
    labels = np.asarray(labels).ravel()
    if labels.dtype != np.bool_ or labels.shape != scores.shape or not labels.any() or not np.isfinite(scores).all():
        raise ValueError("Expected finite interaction scores and aligned nonempty binary labels.")
    order = np.argsort(-np.abs(scores), kind="stable")
    tp = np.cumsum(labels[order])
    n = np.arange(1, len(order) + 1)
    fdp = (n - tp) / n
    by_fdp = np.argsort(fdp, kind="stable")
    x, starts, counts = np.unique(fdp[by_fdp], return_index=True, return_counts=True)
    recall = np.maximum.accumulate(tp[by_fdp]) / tp[-1]
    y = np.add.reduceat(recall, starts) / counts
    return np.interp(np.arange(101) / 100, x, y, left=0, right=1)
