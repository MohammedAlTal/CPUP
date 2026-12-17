from statistics import NormalDist

import numpy as np


LEVELS = (50, 80, 90, 95)
MODELS = ("fixed", "variable")


def variance_losses(predictions, model):
    """Score marginal Gaussian predictions and retain native-unit interval endpoints for each double."""
    keys = ["target_a", "target_b", "panel_id", "development_fold", "n_cells", "scale"]
    scores = predictions[keys].copy()
    scores["model"] = model
    mean = predictions[model]
    variance = predictions[model + "_variance"]
    if not np.isfinite(variance).all() or (variance <= 0).any():
        raise ValueError("Every predictive variance must be positive and finite.")
    residual = predictions.observed - mean
    sigma = np.sqrt(variance)
    scores["observed_log2"] = predictions.observed * scores.scale
    scores["prediction_log2"] = mean * scores.scale
    scores["absolute_error"] = residual.abs()
    scores["squared_error"] = residual ** 2
    scores["standardized_residual"] = residual / sigma
    scores["nll"] = 0.5 * (np.log(2 * np.pi * variance) + residual ** 2 / variance)
    for level in LEVELS:
        radius = NormalDist().inv_cdf(0.5 + level / 200) * sigma
        scores[f"coverage_{level}"] = (residual.abs() <= radius).astype(int)
        scores[f"width_{level}"] = 2 * radius
        if level == 90:
            scores["lower_90_log2"] = (mean - radius) * scores.scale
            scores["upper_90_log2"] = (mean + radius) * scores.scale
            scores["interval_score_90"] = 2 * radius + 20 * (residual.abs() - radius).clip(lower=0)
    return scores
