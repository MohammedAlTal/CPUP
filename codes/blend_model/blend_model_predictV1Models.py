import numpy as np
import pandas as pd

from .ensemble_parent_features import ensemble_parent_features
from .fit_ridge_fold import FEATURE_NAMES


MODEL_IDS = ("zero", "addition", "calibrated_addition", "ridge", "equal_blend",
             "shared_blend", "program_blend", "repeatability_blend")


def predict_v1_models(rows: pd.DataFrame, weights: pd.DataFrame, ridge_fits: pd.DataFrame) -> pd.DataFrame:
    """Apply one frozen set of weights and ridge coefficients to parent-only inputs in native log₂ units."""
    if len(weights["outer_fold"].unique()) != 1 or set(weights["outer_fold"]) != set(ridge_fits["outer_fold"]):
        raise ValueError("Predictions require one matching training scope for weights and ridge fits.")
    keyed_weights, keyed_fits = weights.set_index("panel_id", verify_integrity=True), ridge_fits.set_index(
        "panel_id", verify_integrity=True)
    if set(rows["panel_id"]) != set(keyed_weights.index) or set(rows["panel_id"]) != set(keyed_fits.index):
        raise ValueError("Prediction programs must agree with the fitted programs.")
    outputs = []
    for panel, group in rows.groupby("panel_id", sort=True):
        weight, fit = keyed_weights.loc[panel], keyed_fits.loc[panel]
        scale = float(fit["scale"])
        x = ensemble_parent_features(group["single_a_score"].to_numpy() / scale,
                                     group["single_b_score"].to_numpy() / scale)
        center = fit[[f"train_mean_{name}" for name in FEATURE_NAMES]].to_numpy(dtype=float)
        divisor = fit[[f"train_divisor_{name}" for name in FEATURE_NAMES]].to_numpy(dtype=float)
        slope = fit[[f"coefficient_{name}" for name in FEATURE_NAMES]].to_numpy(dtype=float)
        correction = (fit["intercept"] + ((x - center) / divisor) @ slope) * scale
        addition = group["additive_score"].to_numpy()
        scored = group.drop(columns="additive_score").copy()
        scored["scale"] = scale
        scored["zero"] = 0.0
        scored["addition"] = addition
        scored["calibrated_addition"] = addition * weight["calibration_slope"]
        scored["ridge"] = addition + correction
        scored["equal_blend"] = addition + 0.5 * correction
        scored["shared_blend"] = addition + weight["shared_weight"] * correction
        scored["program_blend"] = addition + weight["program_weight"] * correction
        scored["repeatability_blend"] = addition + weight["repeatability_weight"] * correction
        if not np.isfinite(scored[list(MODEL_IDS)].to_numpy()).all():
            raise ValueError("Every pair and program must have eight finite forecasts.")
        outputs.append(scored)
    return pd.concat(outputs).sort_values(["target_a", "target_b", "panel_id"]).reset_index(drop=True)
