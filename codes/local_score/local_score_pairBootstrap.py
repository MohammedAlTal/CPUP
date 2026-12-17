import numpy as np


def pair_bootstrap(folds, draws=4000, seed=4480):
    """Resample whole held-out pairs within their fixed fold, keeping original fold sizes."""
    folds = np.asarray(folds)
    if folds.ndim != 1 or not len(folds):
        raise ValueError("Supply one fold per held-out pair.")
    rng = np.random.default_rng(seed)
    counts = np.zeros((draws, len(folds)), dtype=np.int16)
    for fold in np.unique(folds):
        idx = np.flatnonzero(folds == fold)
        counts[:, idx] = rng.multinomial(len(idx), np.full(len(idx), 1 / len(idx)), size=draws)
    return counts / len(folds)
