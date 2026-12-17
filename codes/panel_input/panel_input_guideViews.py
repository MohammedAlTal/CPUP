import numpy as np
import pandas as pd

from .audit_pair_views import audit_pair_views
from .observe_view import observe_view


def guide_views(base, cells, counts, genes, pairs, masks, original, weights, scales, seed):
    """Pair opposite physical guides with separate control halves and repeat after swapping references."""
    support = pd.read_csv(base / "pair-support.csv").set_index("pair_id").loc[pairs.pair_id]
    indices = np.flatnonzero(support[["order_1_cells", "order_2_cells"]].min(axis=1).ge(30))
    if len(indices) != 86:
        raise ValueError("Changed dual-order support.")
    eligible = pairs.iloc[indices]
    residuals = pd.read_csv(base / "guide-order-residuals.csv.gz")
    is_double = cells.condition_role.eq("development").to_numpy()
    is_eligible = cells.condition.isin(eligible.pair_id).to_numpy()
    scores, sizes, audits, errors = [], [], [], []
    for name, ordering in [("primary", [1, 2]), ("swapped", [2, 1])]:
        order_masks = []
        for side, keep, order in zip(("A", "B"), masks, ordering):
            selected = (keep & ~is_double) | (is_double & is_eligible & cells.order.eq(order).to_numpy())
            prior = residuals.loc[residuals.assignment.eq(name) & residuals.half.eq(side)]
            result, number, error = observe_view(cells, counts, genes, selected, eligible, original, weights, scales, prior)
            np.testing.assert_array_equal(number, support.iloc[indices][f"order_{order}_cells"])
            scores.append(result)
            sizes.append(number)
            errors.append(error)
            order_masks.append(selected)
        audits.extend(audit_pair_views(cells, *order_masks, "wessels", name + "_guide", int(seed)))
    data = {"guide_pair_idx": indices, "guide_double": np.stack(scores).reshape(2, 2, len(indices), -1),
            "guide_double_cells": np.stack(sizes).reshape(2, 2, len(indices))}
    return data, audits, max(errors), len(residuals)
