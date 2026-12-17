import numpy as np
import pandas as pd
from scipy import sparse


def condition_shifts(cells, counts, mask, role, reference):
    """Compute a condition's endogenous log2 CPM shift against lane-matched reference CPM."""
    measured = cells.loc[mask & cells.condition_role.eq(role)].copy()
    controls = cells.loc[mask & cells.condition_role.eq(reference)].copy()
    groups = measured.groupby("condition", sort=True)
    lanes = controls.groupby("gemgroup", sort=True)
    keys = groups.size().index
    condition_total = groups.library_umis.sum()
    control_total = lanes.library_umis.sum()
    weights = measured.pivot_table(index="condition", columns="gemgroup", values="library_umis",
                                   aggfunc="sum", fill_value=0).reindex(columns=control_total.index, fill_value=0)
    if not np.allclose(weights.sum(axis=1), condition_total) or not len(control_total):
        raise ValueError("A treated library cannot be matched to a reference lane.")
    membership = sparse.csr_matrix((np.ones(len(measured), dtype=np.int64), (groups.ngroup(), measured.index)),
                                   shape=(len(keys), len(cells)))
    ref = sparse.csr_matrix((np.ones(len(controls), dtype=np.int64), (lanes.ngroup(), controls.index)),
                            shape=(len(control_total), len(cells)))
    actual = (membership @ counts).toarray() * (1e6 / condition_total.to_numpy()[:, None])
    control_cpm = (ref @ counts).toarray() * (1e6 / control_total.to_numpy()[:, None])
    expected = weights.div(condition_total, axis=0).to_numpy() @ control_cpm
    return keys, np.log2(actual + .05) - np.log2(expected + .05)
