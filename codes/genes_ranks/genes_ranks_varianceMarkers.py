import numpy as np


def variance_markers(training_shifts, stable_ids):
    """Rank 70 genes on training-single population variance and break ties by stable ID."""
    profiles = np.asarray(training_shifts, dtype=np.float64)
    ids = np.asarray(stable_ids, dtype=str)
    if (profiles.ndim != 2 or profiles.shape[0] < 2 or profiles.shape[1] != len(ids)
            or len(ids) < 70 or ids.ndim != 1 or len(np.unique(ids)) != len(ids)
            or not np.isfinite(profiles).all()):
        raise ValueError("Expected finite training-single expression and at least 70 unique eligible gene IDs.")
    variances = profiles.var(axis=0, ddof=0)
    ranked = np.lexsort((ids, -variances))[:70]
    if variances[ranked[-1]] <= 0:
        raise ValueError("Fewer than 70 eligible genes vary across training singles.")
    return ranked, variances
