import numpy as np


def error_deal(blocks, n, seed):
    """Deal every cell once, rotating assignments across the lane strata of each target or array."""
    rng = np.random.default_rng(seed)
    views = np.full(n,-1,dtype=int)
    offsets = {}
    for (condition, orientation, construct, lane), pos in blocks.items():
        key = (condition,orientation)
        count = 4 if orientation==-1 else 2
        if key not in offsets:
            offsets[key] = rng.integers(count)
        group = (np.arange(len(pos))+offsets[key]) % count
        idx = rng.permutation(pos)
        if (views[idx]!=-1).any():
            raise ValueError("A cell was assigned twice.")
        views[idx] = group if count==4 else 2*group+orientation
        offsets[key] = (offsets[key]+len(pos))%count
    if (views<0).any() or (views>3).any():
        raise ValueError("A cell was omitted or assigned to an invalid view.")
    return views
