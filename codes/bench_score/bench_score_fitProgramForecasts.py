"""Fit two fixed CPUP models using the public benchmark's training pairs."""
import sys
from pathlib import Path

import numpy as np

# Import the same ridge implementation used in the four-program Norman analysis.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "model_ridge"))
from model_ridge_fitRidgeFold import fit_ridge_fold


def fit_program_forecasts(train_a, train_b, train_y, query_a, query_b, scales):
    """Fit residual ridge on the sum alone and on the sum, absolute gap and product."""
    a, b = train_a / scales, train_b / scales
    c, d = query_a / scales, query_b / scales
    fit_x = np.stack((a + b, np.abs(a - b), a * b), axis=2)
    query_x = np.stack((c + d, np.abs(c - d), c * d), axis=2)
    train_residual = train_y / scales - fit_x[:, :, 0]
    forecasts = {}
    for name, terms in (("cpup_calibrated_sum", ("sum",)), ("cpup_ridge", ("sum", "absolute_difference", "product"))):
        prediction = query_x[:, :, 0].copy()
        for i in range(len(scales)):
            gap, _ = fit_ridge_fold(fit_x[:, i, :len(terms)], train_residual[:, i], query_x[:, i, :len(terms)],
                                    feature_names=terms)
            prediction[:, i] += gap
        forecasts[name] = prediction * scales
    return forecasts
