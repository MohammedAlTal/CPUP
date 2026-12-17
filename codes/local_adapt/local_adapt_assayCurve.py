import numpy as np
import pandas as pd

from .budget_predictions import budget_predictions
from .budgets import BUDGETS


def assay_curve(features, truth, anchors, archived, pair_ids, folds, orders):
    """Score nested local calibration sets on identical outer-fold pairs, averaging both cell views and the supplied programs."""
    pair_index = pd.Index(pair_ids)
    n_draws = orders.draw.nunique()
    n_pairs = len(pair_ids)
    errors = np.full((n_draws, len(BUDGETS), n_pairs, 2), np.nan)
    for fold in np.unique(folds):
        held = np.flatnonzero(folds == fold)
        for draw, rows in orders.loc[orders.outer_fold.eq(fold)].groupby("draw"):
            ranked = pair_index.get_indexer(rows.sort_values("position").pair_id)
            if not np.array_equal(np.sort(ranked), np.flatnonzero(folds != fold)):
                raise ValueError("The calibration register must contain exactly the other four folds.")
            for b, budget in enumerate(BUDGETS):
                if draw and budget in ("0", "full"):
                    errors[draw, b, held] = errors[0, b, held]
                    continue
                # The complete fit uses canonical pair order and has no random-draw dependence.
                support = np.sort(ranked) if budget == "full" else ranked[:int(budget)]
                forecast = budget_predictions(features, truth[:, support], anchors, support, held)
                errors[draw, b, held] = np.abs(forecast - truth[:, held, :, None]).mean(axis=(0, 2))
    if not np.isfinite(errors).all():
        raise ValueError("Every draw, budget and pair must have a finite error for both fitted models.")

    reference_errors = np.abs(anchors - truth[..., None]).mean(axis=(0, 2))
    table = pd.MultiIndex.from_product((range(n_draws), BUDGETS, pair_ids),
                                       names=["draw", "budget", "pair_id"]).to_frame(index=False)
    idx = pair_index.get_indexer(table.pair_id)
    table["outer_fold"] = folds[idx]
    available = n_pairs - np.bincount(folds)[folds[idx]]
    table["n_local"] = np.where(table.budget.eq("full"), available, table.budget.replace("full", "0")).astype(int)
    table["adapted"], table["local"] = errors.reshape(-1, 2).T
    table["addition"] = reference_errors[idx, 1]
    table["frozen_source"] = reference_errors[idx, 0]
    table["archived_local_ensemble"] = np.abs(archived - truth).mean(axis=(0, 2))[idx]
    return table
