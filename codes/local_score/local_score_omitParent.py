import numpy as np
import pandas as pd

from .first_sustained import first_sustained


def omit_parent(pair_ids, source, local_full, adapted, budgets):
    """Recompute point recovery after excluding all evaluation pairs sharing each parent gene."""
    partners = pd.Series(pair_ids, dtype=str).str.split("+", regex=False, expand=True)
    if partners.shape[1] != 2 or partners.isna().any().any():
        raise ValueError("Expected one registered A+B identifier per destination pair.")
    rows = []
    for parent in sorted(set(partners[0]) | set(partners[1])):
        keep = ~partners.eq(parent).any(axis=1).to_numpy()
        origin = source[keep].mean()
        full = local_full[keep].mean()
        mae = adapted[keep].mean(axis=0)
        margins = 0.1 * origin + 0.9 * full - mae
        first = first_sustained(margins, budgets) if origin > full else "undefined"
        for j, budget in enumerate(budgets):
            rows.append(dict(omitted_parent=parent, n_remaining=int(np.count_nonzero(keep)), budget=budget,
                             source_mae=origin, full_local_ridge_mae=full, adapted_mae=mae[j],
                             recovery_margin=margins[j], first_sustained_budget=first))
    return pd.DataFrame(rows)
