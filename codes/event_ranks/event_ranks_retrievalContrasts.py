import numpy as np
import pandas as pd

from .retrieval_bootstrap_ap import retrieval_bootstrap_ap


def retrieval_contrasts(blocks, draws=2000):
    """Keep repeated evaluations of each pair together when comparing mean split AP."""
    pairs = pd.Index(np.unique(np.concatenate([b["pairs"] for b in blocks])))
    rng = np.random.default_rng(4552)
    weights = np.vstack([np.ones(len(pairs)),rng.multinomial(len(pairs), np.ones(len(pairs))/len(pairs),size=draws)])
    aps = {}
    for method in blocks[0]["scores"]:
        folds = np.stack([retrieval_bootstrap_ap(b["labels"], b["scores"][method],
                                                weights[:,pairs.get_indexer(b["pairs"])]) for b in blocks])
        aps[method] = folds
    rows = []
    for method in aps:
        if method=="partner":
            continue
        diff = aps["partner"]-aps[method]
        delta = diff.mean(axis=0)
        valid = np.isfinite(delta[1:])
        lo,hi = np.quantile(delta[1:][valid],[.025,.975])
        rows.append(dict(endpoint=blocks[0]["endpoint"],reference=method,change=delta[0],lower_95=lo,upper_95=hi,
                         split_wins=int((diff[:,0]>0).sum()),unique_pairs=len(pairs),valid_draws=valid.sum()))
    return pd.DataFrame(rows)
