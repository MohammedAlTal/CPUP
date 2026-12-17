import numpy as np


def fold_donors(pair_ids, folds, seed=4480):
    """Cyclically reassign whole center vectors within each fixed fold independently of RNA."""
    rng = np.random.default_rng(seed)
    donors = np.full(len(pair_ids), -1, dtype=int)
    for fold in np.unique(folds):
        rows = np.flatnonzero(folds == fold)
        if len(rows) < 2:
            raise ValueError("The shuffled control requires two or more pairs in each fold.")
        canonical = rows[np.argsort(pair_ids[rows], kind="stable")]
        cycle = rng.permutation(canonical)
        donors[cycle] = np.roll(cycle, 1)
    if not np.array_equal(folds, folds[donors]) or np.any(donors == np.arange(len(donors))):
        raise ValueError("Every shuffled donor must be a different pair in the same fold.")
    return donors
