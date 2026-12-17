import numpy as np
import pandas as pd


def calibration_orders(destination, pair_ids, folds):
    """Shuffle eligible pair IDs once per draw so all budgets are nested inside each fixed training fold."""
    screen_code = {"norman": 0, "wessels": 1}[destination]
    source = {"norman": "wessels", "wessels": "norman"}[destination]
    if len(np.unique(pair_ids)) != len(pair_ids) or set(np.unique(folds)) != set(range(1, 6)):
        raise ValueError("Expected unique pairs and the five registered folds.")
    tables = []
    for fold in range(1, 6):
        eligible = np.sort(pair_ids[folds != fold])
        for draw in range(40):
            rng = np.random.default_rng(np.random.SeedSequence([4480, screen_code, fold, draw]))
            tables.append(pd.DataFrame({
                "source": source, "destination": destination, "outer_fold": fold, "draw": draw,
                "position": np.arange(1, len(eligible) + 1), "pair_id": rng.permutation(eligible),
            }))
    return pd.concat(tables, ignore_index=True)
