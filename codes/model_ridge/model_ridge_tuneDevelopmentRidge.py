import numpy as np

from .development_ridge_path import PENALTIES, development_ridge_path


def tune_development_ridge(features, residuals, full_features, full_residual, folds, held):
    """Choose one penalty per design by pooling inner validation errors on full-parent forecasts."""
    train = ~held
    error = np.zeros(len(PENALTIES))
    for fold in np.unique(folds[train]):
        validation = train & (folds == fold)
        corrections = development_ridge_path(features, residuals, train & ~validation, full_features[validation])
        differences = corrections - full_residual[validation][None, :, None]
        error += np.abs(differences).mean(axis=2).sum(axis=1)
    error /= train.sum()
    path = development_ridge_path(features, residuals, train, full_features[held])
    selected = int(error.argmin())
    tuning = {"penalty": PENALTIES[selected], **{
        f"inner_mae_{value:g}": loss for value, loss in zip(PENALTIES, error)
    }}
    return path, path[selected], tuning
