import numpy as np
import pandas as pd

from ..rotation_models.fit_orientation import fit_orientation


def forecast_guide_view(scenario, side, design, inputs):
    """Fit matched parent-only and assayed forecasts on one guide orientation, evaluating only its opposite."""
    scenario_idx = list(inputs["scenarios"]).index(scenario)
    orders = (2, 1) if scenario.endswith("swapped") else (1, 2)
    mixed = scenario == "matched_mixed" or scenario.startswith("fixed_mixed")
    input_order = 0 if mixed else orders[side]
    truth_order = 0 if scenario == "matched_mixed" else orders[1-side]
    opposite = 1 - side
    folds, pair_ids, hidden = inputs["folds"], inputs["pair_ids"], design["hidden"]
    base, common, scale = design["base"], design["common"], design["scale"]
    outcome = design["truth"][scenario_idx, opposite]
    baseline, _ = fit_orientation(base, common, outcome, folds, False, False)
    candidate_parents = np.concatenate((common, design["cycle_parents"]), axis=-1)
    parents_only, _ = fit_orientation(base, candidate_parents, outcome, folds, False, False)
    n = len(hidden)
    count = inputs["input_cells"][scenario_idx]
    checks = inputs["truth_cells"][scenario_idx]
    template = pd.DataFrame(dict(scenario=scenario, input_half="AB"[side], truth_half="AB"[opposite],
                                 input_order=input_order, truth_order=truth_order,
                                 pair_id=np.repeat(pair_ids,n), development_fold=np.repeat(folds,n),
                                 input_cells=np.repeat(count[side],n), truth_cells=np.repeat(checks[opposite],n),
                                 panel_id=np.tile(hidden,len(folds)), scale=np.tile(scale,len(folds)),
                                 observed=(outcome*scale).ravel()))
    frames = []
    for j, assay in enumerate(["none", *inputs["panels"]]):
        predictions = matched_measured = matched_singles = baseline
        if assay != "none":
            measured = design["measured"][scenario_idx, side, :, j-1]
            measurement = np.broadcast_to(measured, (len(base), *measured.shape))
            features = np.concatenate((common, measurement), axis=-1)
            predictions, _ = fit_orientation(base, features, outcome, folds, False, False)
            matched_measured = predictions
            if assay == "cell_cycle":
                matched_features = np.concatenate((candidate_parents, measurement), axis=-1)
                matched_measured, _ = fit_orientation(base, matched_features, outcome, folds, False, False)
                matched_singles = parents_only
        frame = template.assign(assay=assay)
        for model in ["ridge", "ensemble"]:
            frame[model] = (predictions[model] * scale).ravel()
            frame["matched_"+model+"_singles"] = (matched_singles[model] * scale).ravel()
            frame["matched_"+model+"_measured"] = (matched_measured[model] * scale).ravel()
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)
