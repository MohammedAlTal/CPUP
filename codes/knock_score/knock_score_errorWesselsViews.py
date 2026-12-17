import numpy as np
import pandas as pd

from .error_deal import error_deal


def error_wessels_views(meta, values, pairs, parents):
    """Recompute nonlinear single-cell program means and double-minus-singles residuals for disjoint sets."""
    targets = pd.Index(np.unique(parents))
    parent_ids = targets.get_indexer(parents.ravel()).reshape(-1,2)
    cond = pd.Index([*targets,"control",*pairs])
    rows = meta.loc[meta.label.isin(cond)].sort_values("barcode").copy()
    if rows.barcode.duplicated().any():
        raise ValueError("Each barcode should contribute only once.")
    rows["condition"] = cond.get_indexer(rows.label)
    rows["orientation"] = -1
    dual = rows.role.eq("Dual")
    rows.loc[dual,"orientation"] = rows[dual].groupby("label").construct.rank(method="dense").astype(int)-1
    if not rows[dual].groupby("label").orientation.nunique().eq(2).all():
        raise ValueError("Each double needs two array orientations.")
    blocks = rows.groupby(["condition","orientation","construct","lane"],sort=True).indices
    x = values[rows.index]
    c = rows.condition.to_numpy()
    views, support = [], []
    for seed in range(44810,44860):
        allocation = error_deal(blocks,len(rows),seed)
        group = allocation*len(cond)+c
        sizes = np.bincount(group,minlength=4*len(cond)).reshape(4,-1)
        if sizes.min()<1 or sizes.sum()!=len(rows):
            raise ValueError("An empty or repeated condition bin.")
        totals = np.stack([np.bincount(group,weights=col) for col in x.T],axis=1)
        means = totals.reshape(4,len(cond),-1)/sizes[:,:,None]
        double = means[:,len(targets)+1:]
        parent = means[:,parent_ids].sum(2)
        views.append(double-parent+means[:,len(targets),None])
        support.append(sizes)
    return np.stack(views), np.stack(support), cond.to_numpy(dtype=str)
