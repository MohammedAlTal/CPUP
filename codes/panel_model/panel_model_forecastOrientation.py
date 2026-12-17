from itertools import combinations

import numpy as np
import pandas as pd

from ..ensemble_parent_features import ensemble_parent_features
from .fold_donors import fold_donors
from .held_predictions import held_predictions


def forecast_orientation(data, dataset, scenario, seed, rows, input_side, output_side,
                         assayed, truth, n_input, n_truth, measured_ids, projections):
    """Predict opposite-half hidden RNA using the same parent features with true, absent or shuffled center RNA."""
    programs = pd.Index(data["programs"])
    centers = list(data["centers"])
    hidden = [p for p in programs if p not in centers]
    parent_names = pd.Index(data["targets"])
    a = parent_names.get_indexer(data["target_a"][rows])
    b = parent_names.get_indexer(data["target_b"][rows])
    if (a < 0).any() or (b < 0).any() or len(hidden) != 30:
        raise ValueError("Missing parent measurements or hidden endpoints.")
    folds = data["folds"][rows]
    if set(folds) != {1, 2, 3, 4, 5}:
        raise ValueError("Cross-panel evaluation requires the original five folds.")
    subsets = [*combinations(range(1, 6), 2), *[(f,) for f in range(1, 6)]]
    full = data["full_single"]
    half = data["half_single"]
    if half.shape != (10, 2, *full.shape):
        raise ValueError("Expected ten frozen A/B parent partitions.")
    scales = np.maximum(np.sqrt(np.square(full).mean(axis=0)), .05)
    scores = np.concatenate((full[None], half.reshape(-1, *full.shape)), axis=0) / scales
    triples = ensemble_parent_features(scores[:, a], scores[:, b])
    hidden_idx = programs.get_indexer(hidden)
    base = triples[:, :, hidden_idx]
    common = triples[:, :, programs.get_indexer(centers)].reshape(len(scores), len(rows), -1)
    target = truth[:, hidden_idx] / scales[hidden_idx]
    scale = scales[hidden_idx]
    measured = assayed / scales[programs.get_indexer(measured_ids)]
    if not all(np.isfinite(x).all() for x in (common, base, target, measured)):
        raise ValueError("Nonfinite cross-panel input or truth.")
    donors = fold_donors(data["pair_ids"][rows], folds)
    count = len(hidden)
    prediction = pd.DataFrame({
        "dataset": dataset, "scenario": scenario, "seed": seed, "input_half": input_side,
        "truth_half": output_side, "target_a": np.repeat(data["target_a"][rows], count),
        "target_b": np.repeat(data["target_b"][rows], count), "pair_id": np.repeat(data["pair_ids"][rows], count),
        "development_fold": np.repeat(folds, count), "panel_id": np.tile(hidden, len(rows)),
        "scale": np.tile(scale, len(rows)), "observed": truth[:, hidden_idx].ravel(),
        "addition": (base[0, :, :, 0] * scale).ravel(),
        "input_cells": np.repeat(n_input, count), "truth_cells": np.repeat(n_truth, count),
    })
    terms = ["sum", "absolute_difference", "product"]
    root_features = [*terms, *(center + "_" + term for center in centers for term in terms)]
    if projections is not None:
        root_features += [f"pc{i+1}_{term}" for i in range(3) for term in terms]
    parameters = []
    for arm, block in (("singles", None), ("measured", measured), ("shuffled", measured[donors])):
        features = root_features if block is None else [*root_features, *("measured_" + p for p in measured_ids)]
        estimates, fit = held_predictions(base, common, block, target, scale, folds, subsets, projections, features)
        for model in ("ridge", "ensemble", "ordinary"):
            prediction[model + "_" + arm] = estimates[model].ravel()
        if arm == "singles":
            prediction["calibrated_sum"] = estimates["calibrated_sum"].ravel()
        fit = fit.assign(dataset=dataset, scenario=scenario, seed=seed, input_half=input_side,
                         arm=arm, panel_id=np.tile(hidden, 5), scale=np.tile(scale, 5))
        parameters.append(fit)
    assignment = pd.DataFrame({
        "dataset": dataset, "scenario": scenario, "seed": seed, "pair_id": data["pair_ids"][rows],
        "development_fold": folds, "shuffled_source_pair_id": data["pair_ids"][rows][donors]})
    return prediction, pd.concat(parameters, ignore_index=True), assignment
