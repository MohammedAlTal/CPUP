import numpy as np
import pandas as pd

from ..ensemble_parent_features import ensemble_parent_features
from ..fit_ridge_fold import FEATURE_NAMES, fit_ridge_fold


MODEL_COLUMNS = {"sum": (0,), "sum_difference": (0, 1), "sum_product": (0, 2),
                 "sum_difference_product": (0, 1, 2)}


def ablation_folds(measurements):
    """Fit each fixed residual model on four folds and score its untouched fifth fold per program."""
    out, fits = [], []
    for program, data in measurements.groupby("program_id", sort=True):
        data = data.sort_values("pair_id").copy()
        fold = data.development_fold.to_numpy()
        if (not data.pair_id.is_unique or set(fold) != {1, 2, 3, 4, 5}
                or not np.isfinite(data[["parent_a", "parent_b", "observed", "scale"]]).all().all()):
            raise ValueError("Duplicate pairs, missing folds or invalid measurements.")
        predictor = ensemble_parent_features(data.parent_a.to_numpy(), data.parent_b.to_numpy())
        addition = predictor[:, 0]
        residual = data.observed.to_numpy() - addition
        out.append(data.assign(model="addition", predicted=addition))
        for model, columns in MODEL_COLUMNS.items():
            features = predictor[:, columns]
            names = tuple(FEATURE_NAMES[j] for j in columns)
            prediction = np.full(len(data), np.nan)
            for number in sorted(set(fold)):
                held = fold == number
                correction, params = fit_ridge_fold(features[~held], residual[~held], features[held], feature_names=names)
                prediction[held] = addition[held] + correction
                fits.append({"program_id": program, "model": model, "held_fold": number,
                             "train_pairs": int((~held).sum()), "held_pairs": int(held.sum()), **params})
            if not np.isfinite(prediction).all():
                raise ValueError("At least one held-out pair lacks a finite prediction.")
            out.append(data.assign(model=model, predicted=prediction))
    output = pd.concat(out, ignore_index=True)
    output["abs_error"] = (output.predicted - output.observed).abs()
    return output, pd.DataFrame(fits)
