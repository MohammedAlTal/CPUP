import numpy as np
import pandas as pd

from ..cross_panel_inputs.audit_pair_views import audit_pair_views
from .score_guide_mask import score_guide_mask


def guide_score_views(cells, counts, weights, pair_ids, archived):
    """Score the fixed panels in two mixed halves and both guide/control assignments."""
    first = cells.half_a.to_numpy()
    doubles = cells.condition_role.eq("development").to_numpy()
    order = cells.order.to_numpy()
    values, sizes, hashes = [], [], []
    for scenario, order_for_a, old_view in [("matched_mixed", 0, "half"), ("guide_primary", 1, "primary_guide"),
                                             ("guide_swapped", 2, "swapped_guide")]:
        masks = [first, ~first]
        if order_for_a:
            masks = [(keep & ~doubles) | (doubles & (order == seq)) for keep, seq in zip(masks, [order_for_a, 3-order_for_a])]
        if not np.all(masks[0] | masks[1]):
            raise ValueError("The cell partitions must cover all frozen double and D-control cells.")
        evidence = pd.DataFrame(audit_pair_views(cells, *masks, "wessels", old_view, 4500))
        # The old mixed barcode record covers 136 pairs. Its full split was checked before subsetting.
        roles = ["D_control", "development"] if order_for_a else ["D_control"]
        saved = archived.loc[archived.view.eq(old_view) & archived.seed.eq(4500) & archived.role.isin(roles)]
        pd.testing.assert_frame_equal(evidence.loc[evidence.role.isin(roles)].reset_index(drop=True),
                                      saved.reset_index(drop=True))
        hashes.append(evidence.assign(scenario=scenario))
        for keep in masks:
            values.append(score_guide_mask(cells, counts, weights, keep, pair_ids))
            sizes.append(cells.loc[keep & doubles].groupby("condition").size().loc[pair_ids].to_numpy())
    return np.stack(values).reshape(3, 2, len(pair_ids), -1), np.stack(sizes).reshape(3, 2, len(pair_ids)), pd.concat(hashes)
