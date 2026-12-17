import numpy as np
import pandas as pd


def error_norman_views(cells: pd.DataFrame, panels: dict, seeds: np.ndarray, stream: int):
    """Deal each condition's lane and guide strata into four disjoint views and remeasure native shifts."""
    markers = [g for genes in panels.values() for g in genes]
    data = cells[["library_umis", *markers]].to_numpy(dtype=np.int64)
    condition = cells.condition_id.to_numpy(dtype=int) + 1
    lane, lanes = pd.factorize(cells.gemgroup, sort=True)
    stratum = cells.groupby(["condition_id", "gemgroup", "guide_identity"], sort=True).ngroup().to_numpy()
    n, k = condition.max()+1, len(lanes)
    if (condition.min() != 0 or lane.min() < 0 or not np.isfinite(stratum).all()
            or np.any(data < 0) or np.any(data[:, 0] <= 0)):
        raise ValueError("Expected complete lane and guide metadata and positive library totals.")
    # Keep the cyclic offset between successive strata to balance small lanes and guide groups.
    counts = np.bincount(condition, minlength=n)
    order_in_condition = np.arange(len(cells)) - np.repeat(np.cumsum(counts)-counts, counts)
    memberships = np.empty((len(seeds), len(cells)), dtype=np.uint8)
    for i, seed in enumerate(seeds):
        rng = np.random.default_rng([int(seed), stream])
        idx = np.lexsort((rng.random(len(cells)), stratum))
        offset = rng.integers(4, size=n)
        memberships[i, idx] = (order_in_condition + offset[condition[idx]]) % 4

    support = np.empty((len(seeds), 4, n), dtype=np.int32)
    sums = np.zeros((len(seeds), 4, n, k, data.shape[1]), dtype=np.int64)
    for i, view in enumerate(memberships):
        support[i] = np.bincount(n*view.astype(int)+condition, minlength=4*n).reshape(4,n)
        np.add.at(sums[i], (view, condition, lane), data)
    if np.ptp(support,axis=1).max() > 1 or not np.all(support.sum(1)==counts):
        raise ValueError("An unbalanced or incomplete four-way split was produced.")
    full = sums[0].sum(axis=0,keepdims=True)
    if not (sums.sum(axis=1)==full).all():
        raise ValueError("The count totals changed with the partition.")
    all_totals = np.concatenate((full, sums.reshape(-1,n,k,data.shape[1])))
    control = all_totals[:,0]
    libraries = all_totals[:,1:,:,0]
    size = libraries.sum(axis=2,keepdims=True)
    if np.any(size <= 0) or np.any(control[:,:,0] <= 0):
        raise ValueError("A treatment or control lane is missing from a view.")
    cpm = all_totals[:,1:,:,1:].sum(axis=2)/size*1e6
    control_cpm = control[:,:,1:]/control[:,:,:1]*1e6
    matched = (libraries/size) @ control_cpm
    shifts = np.log2(cpm+.05)-np.log2(matched+.05)
    cuts = np.cumsum(list(map(len,panels.values())))[:-1]
    scores = np.stack([z.mean(axis=2) for z in np.split(shifts,cuts,axis=2)],axis=2)
    return scores[0], scores[1:].reshape(len(seeds),4,n-1,len(panels)), support
