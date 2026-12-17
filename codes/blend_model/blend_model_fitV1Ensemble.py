import numpy as np
import pandas as pd

from .cross_fit_weight_terms import cross_fit_weight_terms
from .ensemble_half_features import ensemble_half_features
from .ensemble_parent_features import ensemble_parent_features
from .fit_ensemble_weights import fit_ensemble_weights
from .fit_ridge_fold import fit_ridge_fold
from .predict_v1_models import predict_v1_models
from .ridge_development_rows import ridge_development_rows


def fit_v1_ensemble(
    comparisons: pd.DataFrame, pairs: pd.DataFrame, scales: pd.DataFrame,
    halves: pd.DataFrame, locked_parents: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Train nested development ensembles, refit on all development pairs and forecast the locked pairs."""
    dev = ridge_development_rows(comparisons, pairs, scales)
    keys = ["target_a", "target_b", "panel_id"]
    inputs = [*keys, "single_a_score", "single_b_score", "additive_score"]
    if set(locked_parents.columns) != set([*inputs, "split"]) or not locked_parents["split"].eq("test").all():
        raise ValueError("Locked inputs must be the prediction-only release of parent measurements.")
    test_keys = pairs.loc[pairs["split"].eq("test"), ["target_a", "target_b"]].merge(
        scales[["panel_id"]], how="cross")
    check = test_keys.merge(locked_parents, on=keys, how="outer", validate="one_to_one", indicator=True)
    if (not check["_merge"].eq("both").all()
            or not np.allclose(check["additive_score"], check["single_a_score"] + check["single_b_score"],
                               rtol=1e-12, atol=1e-12)):
        raise ValueError("Locked parent inputs must agree with every frozen test key and additive forecast.")
    scopes = [1, 2, 3, 4, 5, 0]
    all_terms, all_fits = [], []
    for panel, rows in dev.groupby("panel_id", sort=True):
        scale = rows["scale"].iloc[0]
        features = ensemble_parent_features(rows["single_a_score"].to_numpy() / scale,
                                            rows["single_b_score"].to_numpy() / scale)
        addition = rows["additive_score"].to_numpy() / scale
        y = rows["observed_shift"].to_numpy() / scale
        residual = (rows["observed_shift"] - rows["additive_score"]).to_numpy() / scale
        folds = rows["development_fold"].to_numpy(dtype=int)
        half_a, half_b = ensemble_half_features(rows, halves.loc[halves["panel_id"].eq(panel)], scale)
        for outer in scopes:
            train = folds != outer
            terms = cross_fit_weight_terms(features[train], residual[train], folds[train], half_a[train], half_b[train])
            train_addition = addition[train]
            sum_a2 = train_addition @ train_addition
            calibration = np.clip(train_addition @ y[train] / sum_a2, 0, 2) if sum_a2 else 1.0
            all_terms.append({"outer_fold": outer, "panel_id": panel, "calibration_slope": calibration, **terms})
            _, ridge = fit_ridge_fold(features[train], residual[train], features[:0])
            all_fits.append({"outer_fold": outer, "panel_id": panel, "n_train_pairs": int(train.sum()),
                             "scale": scale, **ridge})
    terms, fits = pd.DataFrame(all_terms), pd.DataFrame(all_fits)
    weights = pd.concat([fit_ensemble_weights(group) for _, group in terms.groupby("outer_fold")],
                        ignore_index=True)
    development = []
    for outer in range(1, 6):
        heldout = dev.loc[dev["development_fold"].eq(outer), [*inputs, "development_fold", "n_cells"]]
        scored = predict_v1_models(heldout, weights.loc[weights["outer_fold"].eq(outer)],
                                   fits.loc[fits["outer_fold"].eq(outer)])
        development.append(scored.merge(dev[[*keys, "observed_shift"]], on=keys, validate="one_to_one"))
    return {
        "development_predictions": pd.concat(development).sort_values(keys).reset_index(drop=True),
        "locked_predictions": predict_v1_models(locked_parents[inputs], weights.loc[weights["outer_fold"].eq(0)],
                                                fits.loc[fits["outer_fold"].eq(0)]),
        "weights": weights.sort_values(["outer_fold", "panel_id"]).reset_index(drop=True),
        "ridge_fits": fits.sort_values(["outer_fold", "panel_id"]).reset_index(drop=True),
    }
