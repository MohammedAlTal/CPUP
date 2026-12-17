"""Independently replay the saved development fits using augmented least squares."""

import numpy as np
import pandas as pd


def verify_ablation_replay(measurements, endpoints, pairs, archived):
    """Check the frozen grid, refit every held-out prediction, then verify the published values."""
    included = endpoints.loc[endpoints.role.isin(["primary", "sensitivity"]), ["program_id", "role"]]
    split_cols = ["target_a", "target_b", "development_fold"]
    development = pairs.loc[pairs.split.eq("development"), split_cols]
    expected = development.merge(included, how="cross")
    keys = ["program_id", "role", *split_cols]
    matched = expected.merge(measurements, on=keys, how="outer", validate="one_to_one", indicator=True)
    if len(development) != 104 or set(development.development_fold) != {1, 2, 3, 4, 5}:
        raise ValueError("Expected the five frozen folds of 104 development pairs.")
    if not matched._merge.eq("both").all():
        raise ValueError("Measurement rows differ from the cross of frozen endpoints and development pairs.")
    published = archived.set_index(["program_id", "pair_id", "model"], verify_integrity=True).sort_index()
    features = {"sum": [0], "sum_difference": [0, 1], "sum_product": [0, 2],
                "sum_difference_product": [0, 1, 2]}
    pieces = []
    for _, rows in measurements.groupby("program_id", sort=False):
        parents = rows[["parent_a", "parent_b"]].to_numpy()
        total = parents.sum(axis=1)
        observed = rows.observed.to_numpy()
        target = observed - total
        design = np.column_stack([total, np.abs(parents[:, 0] - parents[:, 1]), parents.prod(axis=1)])
        candidates = {"addition": total}
        for model, indices in features.items():
            prediction = np.full(len(rows), np.nan)
            for fold in range(1, 6):
                held = rows.development_fold.to_numpy() == fold
                train = design[~held][:, indices]
                center = train.mean(axis=0)
                spread = np.where(np.ptp(train, axis=0) == 0, 1.0, train.std(axis=0))
                z_train = (train - center) / spread
                z_valid = (design[held][:, indices] - center) / spread
                y_train = target[~held]
                # Augment the design so ordinary least squares penalizes slopes at lambda = 0.1.
                pseudo_rows = np.eye(len(indices)) * np.sqrt(len(train) * 0.1)
                matrix = np.vstack([z_train, pseudo_rows])
                outcome = np.r_[y_train - y_train.mean(), np.zeros(len(indices))]
                slopes = np.linalg.lstsq(matrix, outcome, rcond=None)[0]
                prediction[held] = total[held] + y_train.mean() + z_valid @ slopes
            candidates[model] = prediction
        for model, forecast in candidates.items():
            piece = rows[["pair_id", *keys, "scale", "observed"]].copy()
            piece["model"] = model
            piece["predicted"] = forecast
            piece["abs_error"] = np.abs(forecast - observed)
            pieces.append(piece)
    rebuilt = pd.concat(pieces, ignore_index=True)
    check = rebuilt.set_index(published.index.names, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(check.index, published.index)
    for name in ["target_a", "target_b", "development_fold", "role"]:
        np.testing.assert_array_equal(check[name], published[name])
    for name in ["scale", "observed", "predicted", "abs_error"]:
        np.testing.assert_allclose(check[name], published[name], atol=1e-10, rtol=1e-10)
    return rebuilt
