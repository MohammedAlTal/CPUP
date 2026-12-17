import hashlib
import json

import numpy as np
import pandas as pd


def retrieval_norman(base):
    """Bind archived Norman profiles to the exact five pair partitions used in the paper."""
    receipt = json.loads((base / "archive-audit.json").read_text())
    for name in ("profiles.npz","splits.csv"):
        if hashlib.sha256((base/name).read_bytes()).hexdigest()!=receipt["compact_sha256"][name]:
            raise ValueError("Norman archive changed.")
    with np.load(base/"profiles.npz",allow_pickle=False) as d:
        x = pd.DataFrame(d["expression"],index=d["condition"],columns=d["genes"])
    splits = pd.read_csv(base/"splits.csv")
    ids = splits.loc[~splits.perturbation.str.contains("ctrl",regex=False)]
    pairs = pd.Index(ids.loc[ids.seed.eq(1),"perturbation"])
    targets = pd.Index(sorted(k[:-5] for k in x.index if k.endswith("+ctrl")))
    parents = pairs.str.split("+",expand=True,regex=False)
    parent = np.column_stack([targets.get_indexer(parents.get_level_values(k)) for k in (0,1)])
    fit = ids.pivot(index="perturbation",columns="seed",values="train").loc[pairs].eq("train").to_numpy().T
    if (fit.shape!=(5,124) or not (fit.sum(1)==62).all() or parent.min()<0 or not pairs.is_unique
            or x.shape!=(225,1000) or len(targets)!=100):
        raise ValueError("Unexpected Norman splits.")
    c = x.loc["ctrl"].to_numpy()
    return dict(genes=x.columns.to_numpy(dtype=str), controls=c, parents=parent, targets=targets.to_numpy(dtype=str),
                singles=x.loc[targets+"+ctrl"].to_numpy()-c, doubles=x.loc[pairs].to_numpy()-c,
                observed=x.loc[pairs].to_numpy(), pairs=pairs.to_numpy(dtype=str),fit=fit)
