from itertools import combinations

import numpy as np
import pandas as pd


def panel_comparisons(loss, weights, group, model, choices, overall_choices):
    """Compare fixed assays with multiplicity-aware rank intervals and score training-selected assays on held pairs."""
    values = loss.pivot(index="pair_id", columns="assay", values=model).sort_index()
    folds = loss[["pair_id", "development_fold"]].drop_duplicates().set_index("pair_id").loc[values.index]
    candidates = sorted(set(values.columns) - {"none"})
    n = len(values)
    errors = values[candidates].to_numpy()
    baseline = values.none.to_numpy()
    mean = errors.mean(axis=0)
    order = np.argsort(mean, kind="stable")
    reported, pairs = [], []
    for rank, col in enumerate(order, 1):
        gains = baseline - errors[:, col]
        low, high = np.quantile(weights @ gains / n, [.025, .975])
        reported.append(dict(endpoint_group=group, model=model, assay=candidates[col], rank=rank, n_pairs=n,
                             absolute_gain=gains.mean(), percent_gain=100*gains.mean()/baseline.mean(), ci_low=low,
                             ci_high=high, measured_mae=mean[col], baseline_mae=baseline.mean(),
                             pairs_improved=int(np.sum(gains > 1e-12))))
    contrasts = list(combinations(range(len(candidates)), 2))
    differences = np.column_stack([errors[:, j] - errors[:, i] for i, j in contrasts])
    estimates = differences.mean(axis=0)
    draws = weights @ differences / n
    spread = draws.std(axis=0, ddof=1)
    centered = np.divide(draws-estimates, spread, out=np.zeros_like(draws), where=spread > 1e-14)
    cutoff = np.quantile(np.abs(centered).max(axis=1), .95)
    for (i, j), gap, width in zip(contrasts, estimates, cutoff * spread):
        pairs.append(dict(endpoint_group=group, model=model, first=candidates[i], second=candidates[j],
                          first_advantage=gap, simultaneous_low=gap-width, simultaneous_high=gap+width))
    top, second = (candidates[i] for i in order[:2])
    intervals = {}
    for row in pairs:
        if row["first"] == top:
            intervals[row["second"]] = (row["simultaneous_low"], row["simultaneous_high"])
        if row["second"] == top:
            intervals[row["first"]] = (-row["simultaneous_high"], -row["simultaneous_low"])
    choices = choices.set_index("outer_fold", verify_integrity=True).chosen_assay
    if set(choices.index) != {1, 2, 3, 4, 5} or not set(choices).issubset(candidates):
        raise ValueError("Each outer fold needs one training-selected assay.")
    picked = folds.development_fold.map(choices)
    chosen = errors[np.arange(n), pd.Index(candidates).get_indexer(picked)]
    leader = dict(endpoint_group=group, model=model, assay=top, runner_up=second,
                  absolute_gain=reported[0]["absolute_gain"], percent_gain=reported[0]["percent_gain"],
                  margin=mean[order[1]]-mean[order[0]], margin_ci_low=intervals[second][0],
                  margin_ci_high=intervals[second][1], unique_leader=all(lo > 0 for lo, hi in intervals.values()),
                  indistinguishable_alternatives="|".join(k for k,(lo, _) in intervals.items() if lo <= 0),
                  outer_folds_selected=int(choices.eq(top).sum()))
    policy = []
    controls = {name: values[name].to_numpy() for name in ("none", "original")}
    if group != "All hidden programs":
        all_assays = overall_choices.set_index("outer_fold", verify_integrity=True).chosen_assay
        all_columns = pd.Index(candidates).get_indexer(folds.development_fold.map(all_assays))
        if (all_columns < 0).any():
            raise ValueError("Missing overall panel choice for an outer fold.")
        controls["overall_training_choice"] = errors[np.arange(n), all_columns]
    for ref, control in controls.items():
        gains = control - chosen
        low, high = np.quantile(weights @ gains / n, [.025, .975])
        policy.append(dict(endpoint_group=group, model=model, reference=ref, n_pairs=n, selected_mae=chosen.mean(),
                           reference_mae=control.mean(), absolute_gain=gains.mean(), percent_gain=100*gains.mean()/control.mean(),
                           ci_low=low, ci_high=high, fold_choices="|".join(choices.sort_index())))
    return reported, pairs, leader, policy
