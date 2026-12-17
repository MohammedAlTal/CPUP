import numpy as np

from .fit_ridge_fold import fit_ridge_fold


def cross_fit_weight_terms(
    features: np.ndarray, residual: np.ndarray, folds: np.ndarray,
    half_a: np.ndarray, half_b: np.ndarray,
) -> dict:
    """Predict each inner fold and accumulate the accuracy and split-half terms for its mixture weight."""
    correction = np.empty(len(features))
    half_correction_diff = np.empty(half_a.shape[:2])
    for fold in np.unique(folds):
        valid = folds == fold
        train = ~valid
        n_valid, n_seeds, n_features = half_a[valid].shape
        heldout_features = np.concatenate((features[valid], half_a[valid].reshape(-1, n_features),
                                            half_b[valid].reshape(-1, n_features)))
        q, _ = fit_ridge_fold(features[train], residual[train], heldout_features)
        correction[valid] = q[:n_valid]
        half_q_a, half_q_b = q[n_valid:].reshape(2, n_valid, n_seeds)
        half_correction_diff[valid] = half_q_a - half_q_b
    half_addition_diff = half_a[:, :, 0] - half_b[:, :, 0]
    return {
        "n_train_pairs": len(features),
        "sum_r2": residual @ residual,
        "sum_qr": correction @ residual,
        "sum_q2": correction @ correction,
        "sum_half_addition_diff2": np.square(half_addition_diff).mean(axis=1).sum(),
        "sum_half_addition_correction_diff": (half_addition_diff * half_correction_diff).mean(axis=1).sum(),
        "sum_half_correction_diff2": np.square(half_correction_diff).mean(axis=1).sum(),
    }
