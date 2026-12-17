import numpy as np

from ..family_inputs.condition_shifts import condition_shifts
from ..response_half_mask import response_half_mask


def parent_scores(cells, counts, original_weights, weights, data):
    """Rebuild the full and twenty half-single forecasts, checking all original anchor scores first."""
    selected = cells.condition_role.isin(["S_control", "single"]).to_numpy()
    parent = cells.loc[selected].reset_index(drop=True).copy()
    parent["condition"] = parent.single_condition
    blocks = list(parent.groupby(["condition_role", "condition", "gemgroup"], sort=True).indices.values())
    views = [np.ones(len(parent), dtype=bool)]
    for seed in range(4500,4510):
        first = response_half_mask(len(parent), blocks, seed)
        views.extend([first, ~first])
    old = np.concatenate((data["full_anchor"][None], data["half_anchor"].reshape(-1, *data["full_anchor"].shape)))
    scores, max_error = [], 0.
    for i, view in enumerate(views):
        targets, shifts = condition_shifts(parent, counts[selected], view, "single", "S_control")
        np.testing.assert_array_equal(targets, data["targets"])
        delta = np.max(np.abs(shifts @ original_weights - old[i]))
        max_error = max(max_error, float(delta))
        scores.append(shifts @ weights)
    if max_error > 1e-10:
        raise ValueError(f"Reconstructed parent RNA differs from the archived inputs: {max_error}.")
    full = scores[0]
    return full, np.stack(scores[1:]).reshape(10, 2, *full.shape), max_error
