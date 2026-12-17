import numpy as np
from scipy.stats import rankdata


def departure_null(profiles, groups, draws=1999):
    """Shuffle matched gene identities jointly across screens and record the maximum edge statistic."""
    n, w = profiles["Norman"], profiles["Wessels"]
    signals = np.vstack([n["signals"]["measured"],n["signals"]["partner"],w["signals"]["shared"],
                         w["signals"]["measured"],w["signals"]["partner"]])
    n_pairs, w_pairs = len(n["pairs"]), len(w["pairs"])
    bins = []
    for feature in ("abundance","dispersion"):
        avg = (rankdata(n[feature])+rankdata(w[feature]))/2
        bins.append(np.searchsorted(np.quantile(avg,[.25,.5,.75]),avg,side="right"))
    strata = 4*bins[0]+bins[1]
    pools = [np.flatnonzero(strata==code) for code in np.unique(strata)]
    rng = np.random.default_rng(44806)
    perm = np.arange(len(strata))
    cuts = np.cumsum([len(g) for g in groups])[:-1]
    sizes = np.array(list(map(len,groups)))
    markers = np.concatenate(groups)
    result = []
    ix = np.triu_indices(len(groups),1)
    for i in range(draws+1):
        if i:
            for pool in pools:
                perm[pool] = rng.permutation(pool)
        # Keep all five views of a marker together under the same reassignment.
        x = np.add.reduceat(signals[:,perm[markers]],np.r_[0,cuts],axis=1)/sizes
        edges = []
        for part, length in ((x[:2*n_pairs],n_pairs),(x[2*n_pairs:],w_pairs)):
            scores = rankdata(part.reshape(-1,length,len(groups)),axis=1)
            scores -= scores.mean(axis=1,keepdims=True)
            scores /= np.linalg.norm(scores,axis=1,keepdims=True)
            edges.append((scores.transpose(0,2,1) @ scores)[:,ix[0],ix[1]])
        e = np.vstack(edges)
        result.append(np.maximum(0,np.maximum(e.min(0),-e.max(0))))
    null = np.stack(result)
    observed, sims = null[0], null[1:]
    if not np.isfinite(null).all():
        raise ValueError("A shuffled program has constant scores.")
    maximum = sims.max(1)
    return dict(weakest=observed, matched_p=(1+(sims>=observed-1e-12).sum(0))/(draws+1),
                max_p=(1+(maximum[:,None]>=observed-1e-12).sum(0))/(draws+1)), maximum, strata
