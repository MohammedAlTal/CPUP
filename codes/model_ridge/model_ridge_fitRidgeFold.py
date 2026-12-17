import numpy as np


FEATURE_NAMES = ("sum", "absolute_difference", "product")
RIDGE_PENALTY = 0.1


def fit_ridge_fold(
    train_features: np.ndarray, train_residuals: np.ndarray, heldout_features: np.ndarray,
    *, feature_names: tuple[str, ...] = FEATURE_NAMES,
) -> tuple[np.ndarray, dict]:
    """Scale features on the training rows, fit penalized slopes and predict corrections for held-out rows."""
    if train_features.shape[1] != len(feature_names) or heldout_features.shape[1] != len(feature_names):
        raise ValueError("Feature names must match the train and held-out columns.")
    center = train_features.mean(axis=0)
    spread = train_features.std(axis=0, ddof=0)
    constant = np.ptp(train_features, axis=0) == 0
    center[constant] = train_features[0, constant]
    spread[constant] = 0
    divisor = np.where(spread == 0, 1.0, spread)
    z_train = (train_features - center) / divisor
    intercept = train_residuals.mean()
    gram = z_train.T @ z_train / len(z_train)
    slopes = np.linalg.solve(gram + RIDGE_PENALTY * np.eye(len(feature_names)),
                             z_train.T @ (train_residuals - intercept) / len(z_train))
    z_heldout = (heldout_features - center) / divisor
    correction = intercept + z_heldout @ slopes
    parameters = {"penalty": RIDGE_PENALTY, "intercept": intercept}
    for name, mean, sd, denominator, beta in zip(feature_names, center, spread, divisor, slopes):
        parameters.update({f"train_mean_{name}": mean, f"train_sd_{name}": sd,
                           f"train_divisor_{name}": denominator, f"coefficient_{name}": beta})
    return correction, parameters
