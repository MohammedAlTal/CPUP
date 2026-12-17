import hashlib
import json

import numpy as np
import pandas as pd

from .benchmark_archive import HASHES, benchmark_archive
from .benchmark_interaction_scores import LOWER, UPPER
from .retrieval_metrics import retrieval_metrics


def retrieval_archive(root, cache, output):
    """Recompute extra metrics from archived predictions and validate all published curve coordinates."""
    x, splits, _, predictions = benchmark_archive(cache)
    ref = pd.read_csv(root/"results/published_benchmark/published-curves.csv")
    rows, curves = [], []
    for k, part in splits.groupby("seed"):
        held = part.loc[part.train.ne("train"),"perturbation"]
        additive = predictions[f"{k}-additive_model"]
        delta = x.loc[held].to_numpy()-additive
        labels = (delta<LOWER)|(delta>UPPER)
        for method in sorted(ref.method.unique()):
            profile = x.loc["ctrl"].to_numpy() if method=="no_change" else predictions[f"{k}-{method}"]
            difference = profile-additive
            detail, curve, _ = retrieval_metrics(labels,delta,additive-x.loc["ctrl"].to_numpy(),
                                                 abs(difference),np.sign(difference))
            rows.append(dict(split=k,method=method,**detail))
            curves.append(pd.DataFrame({"method":method,"grid":np.arange(101),"tpr":curve}))
    test = pd.concat(curves).groupby(["method","grid"]).tpr.mean()
    expected = ref.assign(grid=np.rint(ref.fdp*100).astype(int)).set_index(["method","grid"]).tpr
    error = abs(test-expected)
    if len(error)!=808 or not np.isfinite(error).all() or error.max()>1e-12:
        raise ValueError("Official curves do not match the independently extracted archive.")
    output.mkdir(exist_ok=True,parents=True)
    file = output/"reference-metrics.csv"
    pd.DataFrame(rows).to_csv(file,index=False,float_format="%.15g")
    receipt = dict(archive_sha256=HASHES,verified_points=len(error),max_error=error.max(),
                   metrics_sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                   attribution="Ahlmann-Eltze, Huber and Anders (2025), doi:10.1038/s41592-025-02772-6. "
                               "CDSE metrics on the archived predictions, doi:10.5281/zenodo.16092690.")
    (output/"reference-audit.json").write_text(json.dumps(receipt,indent=2)+"\n")
    return file
