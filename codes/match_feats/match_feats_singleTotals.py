import numpy as np
from scipy import sparse


def single_totals(cells, counts, mask):
    """Pool selected marker UMIs and endogenous lane libraries within each single or control group."""
    measured = cells.loc[mask & cells.condition_role.eq("single")]
    controls = cells.loc[mask & cells.condition_role.eq("S_control")]
    groups = measured.groupby("condition", sort=True)
    lanes = controls.groupby("gemgroup", sort=True)
    targets = groups.size().index
    control_lane = lanes.library_umis.sum()
    target_lane = measured.pivot_table(index="condition", columns="gemgroup", values="library_umis",
                                       aggfunc="sum", fill_value=0).reindex(columns=control_lane.index, fill_value=0)
    if not np.array_equal(target_lane.sum(axis=1), groups.library_umis.sum()) or not len(control_lane):
        raise ValueError("Every treated library must match a reference lane.")
    pooled = []
    for frame, grouped, size in [(measured, groups, len(targets)), (controls, lanes, len(control_lane))]:
        membership = sparse.csr_matrix((np.ones(len(frame), dtype=np.int64), (grouped.ngroup(), frame.index)),
                                       shape=(size, len(cells)))
        pooled.append((membership @ counts).toarray())
    totals = dict(zip(("case_counts", "control_counts", "target_lane_umis", "control_lane_umis"),
                      [*pooled, target_lane.to_numpy(), control_lane.to_numpy()]))
    for name, value in totals.items():
        if value.dtype.kind not in "iu" or value.max() > np.iinfo(np.uint32).max:
            raise ValueError(f"{name} cannot be stored as exact uint32 counts.")
        totals[name] = value.astype(np.uint32)
    return targets.to_numpy(dtype=str), control_lane.index.to_numpy(dtype=str), totals
