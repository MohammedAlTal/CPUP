import numpy as np
import pandas as pd


READOUTS = {"archived_log": ("log", "unbounded_log_null_log"),
            "log_on_log": ("log", "log_null_log"), "linear_on_log": ("log", "linear_null_log"),
            "log_on_cpm": ("cpm", "log_null_cpm"), "linear_on_cpm": ("cpm", "linear_null_cpm")}


def scale_departures(forecasts):
    """Use the other four folds to set a program-specific threshold for each forecast and readout."""
    labels = forecasts.copy()
    if (labels.duplicated(["pair_id", "program_id"]).any()
            or labels.groupby("pair_id").development_fold.nunique().ne(1).any()
            or set(labels.development_fold) != set(range(1, 6))):
        raise ValueError("Every pair-program requires one observation and a consistent frozen fold.")
    labels["any_clipped"] = labels.negative_log_markers.gt(0) | labels.negative_linear_markers.gt(0)
    residual_cols = []
    for name, (space, forecast) in READOUTS.items():
        residual = f"{name}_residual"
        labels[residual] = (labels[f"observed_{space}"] - labels[forecast]) / labels[f"{space}_scale"]
        residual_cols.append(residual)
    if not np.isfinite(labels[residual_cols]).all().all():
        raise ValueError("Departure scoring requires finite program responses and positive scales.")
    cutoffs = []
    for held in sorted(labels.development_fold.unique()):
        train = labels.loc[labels.development_fold.ne(held)]
        programs = train.groupby("program_id")[residual_cols]
        # A large departure is measured by magnitude, regardless of its sign.
        thresholds = train[residual_cols].abs().groupby(train.program_id).quantile(.90)
        thresholds.columns = [name + "_cutoff" for name in READOUTS]
        thresholds["n_train_pairs"] = programs.size()
        cutoffs.append(thresholds.reset_index().assign(development_fold=held))
    cutoffs = pd.concat(cutoffs, ignore_index=True)
    labels = labels.merge(cutoffs, on=["program_id", "development_fold"], validate="many_to_one")
    for name in READOUTS:
        residual, threshold = labels[name + "_residual"], labels[name + "_cutoff"]
        labels[name + "_direction"] = np.select([residual.gt(threshold), residual.lt(-threshold)],
                                                 ["above", "below"], default="ordinary")
    return labels, cutoffs
