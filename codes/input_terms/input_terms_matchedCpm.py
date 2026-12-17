import numpy as np


def matched_cpm(lanes, genes, role, control):
    """Compute marker CPM and the matched control CPM from the treated libraries’ lane mixture."""
    treated = lanes.loc[lanes.condition_role.eq(role)]
    references = lanes.loc[lanes.condition_role.eq(control)].groupby("gemgroup")[["library_umis", *genes]].sum()
    counts = treated.groupby("condition")[["library_umis", *genes]].sum()
    weights = treated.pivot(index="condition", columns="gemgroup", values="library_umis").fillna(0)
    weights = weights.div(counts.library_umis, axis=0)
    if not len(counts) or not weights.columns.isin(references.index).all() or not np.allclose(weights.sum(axis=1), 1):
        raise ValueError(f"Missing {control} reference for a {role} library.")
    actual = 1e6 * counts[genes].div(counts.library_umis, axis=0)
    lane_cpm = 1e6 * references[genes].div(references.library_umis, axis=0)
    expected = weights.dot(lane_cpm.loc[weights.columns])
    return actual, expected
