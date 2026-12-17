import numpy as np
import pandas as pd


MODELS = ("addition", "calibrated", "nonlinear")


def label_large_events(predictions, archived_thresholds):
    """Recalculate each held fold's training-only cutoff and label signed departures from raw addition."""
    keys = ["program_id", "development_fold"]
    columns = ["role", "pair_id", "target_a", "target_b", *keys]
    labels = predictions[columns].copy()
    if labels.duplicated(["pair_id", "program_id"]).any():
        raise ValueError("Each pair and program must have one out-of-fold prediction.")
    delta = predictions.observed - predictions.addition
    cutoffs = []
    for fold in sorted(labels.development_fold.unique()):
        train = labels.development_fold.ne(fold)
        groups = delta[train].abs().groupby(labels.loc[train, "program_id"])
        values = groups.quantile(.90).rename("cutoff").to_frame()
        values["n_train"] = groups.size()
        cutoffs.append(values.reset_index().assign(development_fold=fold))
    expected = archived_thresholds.rename(columns={"held_fold": "development_fold"}).set_index(keys)
    actual = pd.concat(cutoffs, ignore_index=True).set_index(keys).sort_index()
    pd.testing.assert_index_equal(actual.index, expected.sort_index().index)
    np.testing.assert_allclose(actual.cutoff, expected.loc[actual.index, "large_departure_cutoff"], atol=1e-10, rtol=1e-10)
    np.testing.assert_array_equal(actual.n_train, expected.loc[actual.index, "n_training_pairs"])
    labels = labels.join(actual.cutoff, on=keys, validate="many_to_one")
    for name in ["observed", *MODELS]:
        residual = predictions[name] - predictions.addition
        labels[name + "_direction"] = np.select([residual > labels.cutoff, residual < -labels.cutoff],
                                                ["above", "below"], default="ordinary")
    return labels
