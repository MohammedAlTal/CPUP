import numpy as np
import pandas as pd

from .fit_variance_fold import DEPTH_CHECKS
from .variance_losses import LEVELS, MODELS, variance_losses


def variance_summary(predictions, fits):
    """Compare point error, marginal calibration and sharpness across programs, folds and sampling depths."""
    scores = pd.concat([variance_losses(predictions, model) for model in MODELS], ignore_index=True)
    scores["depth_band"] = pd.cut(scores.n_cells, [0, 149, 299, np.inf], labels=["<150", "150–299", "300+"])
    rows = []
    for model, frame in scores.groupby("model"):
        scopes = [("overall", "all", frame)]
        for field in ("panel_id", "development_fold", "depth_band"):
            scopes.extend((field, str(label), block) for label, block in frame.groupby(field, observed=True))
        for field, label, block in scopes:
            row = {"scope": field, "group": label, "model": model,
                   "pairs": len(block[["target_a", "target_b"]].drop_duplicates()), "forecasts": len(block),
                   "mae": block.absolute_error.mean(), "rmse": np.sqrt(block.squared_error.mean()),
                   "nll": block.nll.mean(), "interval_score_90": block.interval_score_90.mean(),
                   "residual_mean_z": block.standardized_residual.mean(),
                   "residual_rms_z": np.sqrt((block.standardized_residual ** 2).mean())}
            for level in LEVELS:
                row[f"coverage_{level}"] = block[f"coverage_{level}"].mean()
                row[f"width_{level}"] = block[f"width_{level}"].mean()
            rows.append(row)
    references = []
    for name in ("addition", "repeatability_blend", *MODELS):
        err = predictions[name] - predictions.observed
        references.append({"model": name, "mae": err.abs().mean(), "rmse": np.sqrt((err ** 2).mean())})
    # Hold the observed outcomes fixed when varying the assumed future depth.
    joined = predictions.merge(fits[["panel_id", "development_fold", "depth_intercept", "depth_slope"]],
                               on=["panel_id", "development_fold"], validate="many_to_one")
    scenarios = []
    for depth in DEPTH_CHECKS:
        variance = joined.remaining_variance + joined.parent_variance + joined.depth_intercept + joined.depth_slope / depth
        trial = variance_losses(joined.assign(variable_variance=variance), "variable")
        scenarios.append({"planned_cells": depth, "nll": trial.nll.mean(), "coverage_90": trial.coverage_90.mean(),
                          "width_90": trial.width_90.mean(), "interval_score_90": trial.interval_score_90.mean()})
    return {"scores": scores, "summary": pd.DataFrame(rows), "point-baselines": pd.DataFrame(references),
            "planned-depth": pd.DataFrame(scenarios)}
