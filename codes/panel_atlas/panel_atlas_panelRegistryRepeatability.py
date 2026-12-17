import numpy as np
from scipy.stats import rankdata


def panel_registry_repeatability(scores: np.ndarray) -> np.ndarray:
    """Correlate target ranks between the paired cell halves for each split and marker set."""
    ranked = rankdata(scores[1:], axis=1)
    ranked -= ranked.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(ranked, axis=1, keepdims=True)
    if np.any(norms == 0):
        raise ValueError("A constant half score has undefined target ranking.")
    ranked /= norms
    return np.sum(ranked[::2] * ranked[1::2], axis=1)
