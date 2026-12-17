import numpy as np
import pandas as pd

from .review_inputs import CUTOFFS, RESIDUALS


def half_directions(halves, frozen):
    """Classify each half using the original thresholds and its own other-fold measurement thresholds."""
    keys = ["seed", "half", "program_id"]
    local = []
    for fold in sorted(halves.development_fold.unique()):
        train = halves.loc[halves.development_fold.ne(fold)]
        cut = train[RESIDUALS].abs().groupby([train[k] for k in keys]).quantile(.9)
        cut.columns = ["half_" + k for k in CUTOFFS]
        cut["n_train_pairs"] = train.groupby(keys).size()
        local.append(cut.reset_index().assign(development_fold=fold))
    local = pd.concat(local, ignore_index=True)
    scored = halves.merge(frozen, on=["program_id", "development_fold"], validate="many_to_one")
    scored = scored.merge(local, on=[*keys, "development_fold"], validate="many_to_one")
    if len(scored) != len(halves):
        raise ValueError("Every half observation must match both sets of thresholds.")
    residuals = scored[RESIDUALS].to_numpy()
    for prefix in ["", "half_"]:
        cut = scored[[prefix + k for k in CUTOFFS]].to_numpy()
        if not (cut > 0).all() or not np.isfinite(cut).all():
            raise ValueError("Expected a finite positive threshold for every readout.")
        scored[prefix + "direction"] = np.select([(residuals > cut).all(axis=1), (residuals < -cut).all(axis=1)],
                                                  ["above", "below"], default="ordinary")
    return scored, local
