import numpy as np
import pandas as pd

from ..local_adaptation.budgets import BUDGETS


MODELS = ("adapted", "local", "addition", "frozen_source")
N_DRAWS = 40


def paired_error_arrays(rows, endpoint_column, endpoints):
    """Align endpoints and budgets on identical pairs and draws, then average over each sampling unit separately."""
    pairs = rows[["pair_id", "outer_fold"]].drop_duplicates().sort_values(["outer_fold", "pair_id"])
    if not pairs.pair_id.is_unique or set(pairs.outer_fold) != set(range(1, 6)):
        raise ValueError("Each evaluation pair must belong to exactly one of the five frozen folds.")
    if set(rows[endpoint_column]) != set(endpoints) or set(rows.budget) != set(BUDGETS):
        raise ValueError("Every registered endpoint and budget must appear exactly as named.")
    labels = [list(endpoints), list(BUDGETS), range(N_DRAWS), pairs.pair_id]
    keys = [endpoint_column, "budget", "draw", "pair_id"]
    index = pd.MultiIndex.from_product(labels, names=keys)
    frame = rows.set_index(keys, verify_integrity=True)
    if len(frame) != len(index):
        raise ValueError("The error archive must cover every draw, endpoint, budget and held-out pair.")
    frame = frame.reindex(index)
    folds = pairs.outer_fold.to_numpy()
    n_pairs = len(folds)
    full_counts = n_pairs - np.bincount(folds)[folds]
    expected = np.stack([full_counts if budget == "full" else np.full(n_pairs, int(budget)) for budget in BUDGETS])
    prefix = (len(endpoints), len(BUDGETS), N_DRAWS, n_pairs)
    if not (frame.n_local.to_numpy().reshape(prefix) == expected[None, :, None, :]).all():
        raise ValueError("Unexpected local label count or missing evaluation pair.")
    losses = frame[list(MODELS)].to_numpy().reshape(*prefix, len(MODELS))
    if not np.isfinite(losses).all() or (losses < 0).any():
        raise ValueError("Each pair score must be a finite nonnegative error.")

    # Frozen reference forecasts can change across pairs and groups, but never across draws or budgets.
    np.testing.assert_allclose(losses[..., 2:] - losses[:, :1, :1, :, 2:], 0, atol=1e-10, rtol=0)
    for budget_idx in (0, -1):
        endpoint = losses[:, budget_idx]
        np.testing.assert_allclose(endpoint - endpoint[:, :1], 0, atol=1e-10, rtol=0)
    np.testing.assert_allclose(losses[:, 0, ..., 0], losses[:, 0, ..., 3], atol=1e-10, rtol=0)
    np.testing.assert_allclose(losses[:, 0, ..., 1], losses[:, 0, ..., 2], atol=1e-10, rtol=0)
    # Keep the pair or training draw as the first axis, followed by endpoint, budget and model.
    return folds, losses.mean(axis=2).transpose(2, 0, 1, 3), losses.mean(axis=3).transpose(2, 0, 1, 3)
