import numpy as np
import pandas as pd

from ..family_inputs.condition_shifts import condition_shifts


def native_departure(cells, counts, keep, weights, pairs):
    """Subtract the two single shifts from each double shift using one disjoint cell allocation."""
    singles, x = condition_shifts(cells, counts, keep, "single", "S_control")
    doubles, y = condition_shifts(cells, counts, keep, "development", "D_control")
    a, b = [pd.Index(singles).get_indexer(pairs[key]) for key in ["target_a", "target_b"]]
    i = pd.Index(doubles).get_indexer(pairs.pair_id)
    if min(a.min(), b.min(), i.min()) < 0:
        raise ValueError("Every analyzed pair requires its two parent singles and double.")
    return (y[i] - x[a] - x[b]) @ weights
