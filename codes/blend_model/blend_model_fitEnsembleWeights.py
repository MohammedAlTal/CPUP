import numpy as np
import pandas as pd


REPEATABILITY_PENALTY = 0.25


def fit_ensemble_weights(terms: pd.DataFrame) -> pd.DataFrame:
    """Fit shared, program-specific and repeatability-penalized weights from cross-fitted training terms."""
    weights = terms.copy()
    sum_q2 = weights["sum_q2"].sum()
    shared = np.clip(weights["sum_qr"].sum() / sum_q2, 0, 1) if sum_q2 else 0.0
    tau = 10 * sum_q2 / weights["n_train_pairs"].sum()
    weights["shared_weight"] = shared
    weights["pooling_strength"] = tau
    weights["experts_agree_on_training_oof"] = weights["sum_q2"].eq(0)
    for penalty, column in ((0.0, "program_weight"), (REPEATABILITY_PENALTY, "repeatability_weight")):
        numerator = weights["sum_qr"] + tau * shared - penalty * weights["sum_half_addition_correction_diff"]
        denominator = weights["sum_q2"] + tau + penalty * weights["sum_half_correction_diff2"]
        weights[column] = numerator.div(denominator.where(denominator.gt(0))).fillna(shared).clip(0, 1)
        w = weights[column]
        discrepancy = (weights["sum_half_addition_diff2"] + 2 * w * weights["sum_half_addition_correction_diff"]
                       + w ** 2 * weights["sum_half_correction_diff2"])
        weights[f"mean_half_discrepancy_{column}"] = discrepancy.clip(lower=0) / weights["n_train_pairs"]
    weights["repeatability_penalty"] = REPEATABILITY_PENALTY
    return weights
