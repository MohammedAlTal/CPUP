import numpy as np
import pandas as pd


def event_recovery(primary, dataset):
    """Call directional departures against other-fold size cutoffs and evaluate each physical orientation."""
    keys = ["input_half", "development_fold", "panel_id"]
    methods = ["ridge_singles", "ridge_measured", "ensemble_singles", "ensemble_measured"]
    rows = primary.copy()
    rows["residual"] = rows.observed - rows.addition
    cutoffs = []
    for (side, fold), group in rows.groupby(keys[:2]):
        others = rows.loc[rows.input_half.eq(side) & rows.development_fold.ne(fold)]
        cutoff = others.assign(size=others.residual.abs()).groupby("panel_id")["size"].quantile(.90)
        cutoffs.append(cutoff.rename("cutoff").reset_index().assign(input_half=side, development_fold=fold))
    rows = rows.merge(pd.concat(cutoffs), on=keys, validate="many_to_one")
    records = []
    for side, group in rows.groupby("input_half"):
        for method in methods:
            for direction, sign in [("above", 1), ("below", -1)]:
                case = sign*group.residual > group.cutoff
                called = sign*(group[method] - group.addition) > group.cutoff
                hit = (called & case).sum()
                records.append(dict(dataset=dataset, input_half=side, model=method, direction=direction,
                                    n_pair_programs=len(group), observed_events=int(case.sum()), predicted_events=int(called.sum()),
                                    correct_events=int(hit), prevalence=case.mean(), recall=hit/case.sum() if case.any() else np.nan,
                                    precision=hit/called.sum() if called.any() else np.nan))
    return pd.DataFrame(records)
