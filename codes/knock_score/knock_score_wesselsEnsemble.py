import numpy as np
import pandas as pd

from .cross_fit_weight_terms import cross_fit_weight_terms
from .ensemble_half_features import ensemble_half_features
from .ensemble_parent_features import ensemble_parent_features
from .fit_ensemble_weights import fit_ensemble_weights
from .fit_ridge_fold import fit_ridge_fold
from .predict_v1_models import predict_v1_models
from .ridge_development_rows import ridge_development_rows


def wessels_ensemble(arrays):
    """Apply the frozen Norman training procedure with new THP-1 measurements and no locked rows."""
    pairs = pd.DataFrame({k: arrays[k] for k in ("target_a", "target_b")})
    pairs = pairs.assign(development_fold=arrays["folds"], n_cells=arrays["double_n"], split="development")
    targets = pd.Index(arrays["targets"])
    a, b = (targets.get_indexer(pairs[k]) for k in ("target_a", "target_b"))
    if min(a.min(), b.min()) < 0 or len(targets) != 26 or not targets.is_unique:
        raise ValueError("Unexpected Wessels singles.")
    scales = pd.DataFrame({"panel_id": arrays["panels"], "scale": np.sqrt((arrays["singles"] ** 2).mean(axis=0))})
    scores, halves = [], []
    for j, (panel, scale) in enumerate(scales.itertuples(index=False)):
        x = arrays["singles"][:, j]
        scores.append(pairs.assign(panel_id=panel, scale=scale, single_a_score=x[a], single_b_score=x[b],
                                   additive_score=x[a] + x[b], observed_shift=arrays["doubles"][:, j]))
        for i, (first, second) in enumerate(arrays["halves"]):
            halves.append(pd.DataFrame({"target": targets, "panel_id": panel, "seed": 4500 + i,
                                        "score_a": first[:, j], "score_b": second[:, j]}))
    scores = pd.concat(scores, ignore_index=True)
    dev = ridge_development_rows(scores, pairs, scales)
    halves = pd.concat(halves, ignore_index=True)
    keys = ["target_a", "target_b", "panel_id"]
    inputs = [*keys, "single_a_score", "single_b_score", "additive_score"]
    scopes = range(1, 6)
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
        "weights": weights.sort_values(["outer_fold", "panel_id"]).reset_index(drop=True),
        "ridge_fits": fits.sort_values(["outer_fold", "panel_id"]).reset_index(drop=True),
    }
