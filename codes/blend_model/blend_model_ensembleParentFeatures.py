import numpy as np


def ensemble_parent_features(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Combine scaled parent shifts into their sum, absolute difference and product."""
    return np.stack((a + b, np.abs(a - b), a * b), axis=-1)
