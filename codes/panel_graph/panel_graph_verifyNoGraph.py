import numpy as np
import pandas as pd


def verify_no_graph(predictions, archive, primary_seed):
    """Match every no-graph ridge and ensemble forecast and all hidden outcomes to the original primary run."""
    keys = ["input_half", "pair_id", "panel_id", "development_fold"]
    columns = [*keys, "scenario", "seed", "ridge_measured", "ensemble_measured", "observed", "scale"]
    reference = pd.read_csv(archive, usecols=columns)
    reference = reference.loc[reference.scenario.eq("mixed") & reference.seed.eq(primary_seed)]
    reference = reference.set_index(keys, verify_integrity=True).sort_index()
    forecast = predictions.loc[predictions.graph.eq("none")].set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(forecast.index, reference.index)
    errors = {}
    for column in ("ridge", "ensemble", "scale", "observed"):
        rhs = column+"_measured" if column in {"ridge", "ensemble"} else column
        errors[column] = float(np.max(np.abs(forecast[column]-reference[rhs])))
    if any(value > 1e-8 for value in errors.values()):
        raise ValueError(f"No-graph replay failed for {errors}.")
    return errors
