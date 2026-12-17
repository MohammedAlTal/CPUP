"""Reconcile the held-target solver with the earlier fixed-panel benchmark."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..random_family_features.iter_random_families import iter_random_families
from .predict_ridge_scope import predict_ridge_scope


def verify_registered_ridge(root, pairs, anchors, parents, folds, programs, outcomes):
    """Replay the registered biological endpoint forecasts and the first matched control's pair losses."""
    root = Path(root)
    family = "E_coresponse"
    score_columns = ["target_a", "target_b", "development_fold"]
    endpoints = pd.read_csv(root / "results/family_models/norman-development-common.csv.gz",
                            usecols=[*score_columns, "panel_id", "family", "ridge"])
    pair_index = pd.MultiIndex.from_arrays([*pairs, folds], names=score_columns)
    expected_predictions = endpoints.loc[endpoints.family.eq(family)].pivot(index=score_columns, columns="panel_id", values="ridge")
    expected_predictions = expected_predictions.loc[pair_index, programs].to_numpy()
    old = pd.read_csv(root / "results/random_family_models/pair-errors.csv.gz",
                      usecols=["dataset", "family", "draw", *score_columns, "ridge_mae"])
    old = old.loc[old.dataset.eq("norman") & old.family.eq(family) & old.draw.isin([0, 1])]
    expected_losses = old.pivot(index="draw", columns=score_columns, values="ridge_mae").loc[[0, 1], pair_index].to_numpy()
    scale = np.maximum(.05, np.sqrt(np.mean(anchors**2, axis=0)))
    predictions = np.full((2, *outcomes.shape), np.nan)
    with TemporaryDirectory(prefix="cdse-held-ridge-check-") as scratch, threadpool_limits(limits=1):
        for draw, name, singles, _ in iter_random_families(root, "norman", 1, Path(scratch)):
            if name != family:
                continue
            for fold in range(1, 6):
                held = folds == fold
                out, _, _ = predict_ridge_scope(anchors, singles[None], parents, ~held, held, outcomes[~held], scale)
                predictions[draw, held] = out[0]
    pair_errors = np.mean(np.abs(predictions - outcomes) / scale, axis=2)
    np.testing.assert_allclose(predictions[0], expected_predictions, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(pair_errors, expected_losses, rtol=1e-10, atol=1e-10)
    return {"biological_endpoint_predictions": expected_predictions.size,
            "prediction_max_abs_difference": float(np.max(np.abs(predictions[0] - expected_predictions))),
            "biological_and_matched_pair_errors": expected_losses.size,
            "pair_error_max_abs_difference": float(np.max(np.abs(pair_errors - expected_losses)))}
