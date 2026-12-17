import numpy as np
import pandas as pd

from .retrieval_contrasts import retrieval_contrasts
from .retrieval_metrics import retrieval_metrics
from .retrieval_sensitivity import retrieval_sensitivity


def retrieval_tables(blocks,archive,reference):
    """Summarize both screens and join published reference results only on the original endpoint."""
    rows, details, curves, checks, metadata, top = [], [], [], [], [], []
    for b in blocks:
        y = b["labels"]
        meta = dict(endpoint=b["endpoint"],split=b["split"])
        metadata.append(dict(**meta,train_n=b["train_n"],threshold=b["threshold"],pairs=len(y),
                             positive_pairs=y.any(axis=1).sum(),positives=y.sum()))
        checks.extend(retrieval_sensitivity(b))
        for method, scores in b["scores"].items():
            sign = b["signs"][method]
            record,curve,first = retrieval_metrics(y,b["residual"],b["additive"],scores,sign)
            rows.append(dict(**meta,method=method,**record))
            if b["screen"]=="Norman":
                curves.append(pd.DataFrame({"method":method,"fdp":np.arange(101)/100,
                                            "split":b["split"],"tpr":curve}))
            if method not in ("partner","ridge","singles_tail","no_change"):
                continue
            i,j = np.unravel_index(first,y.shape)
            top.append(pd.DataFrame(dict(**meta,method=method,rank=np.arange(1,101),pair=b["pairs"][i],
                                         gene=b["genes"][j],score=scores[i,j],predicted_direction=sign[i,j],
                                         additive=b["additive"][i,j],measured_residual=b["residual"][i,j],hit=y[i,j])))
            for idx,pair in enumerate(b["pairs"]):
                details.append(dict(**meta,method=method,pair=pair,parents_seen=b["seen"][idx],
                                    hits100=int(y[i[i==idx],j[i==idx]].sum()),calls100=int((i==idx).sum()),
                                    positives=int(y[idx].sum())))
    local = pd.DataFrame(rows)
    source = archive.query("method != 'no_change'").assign(endpoint="published")
    all_scores = pd.concat([local,source],ignore_index=True)
    if all_scores.duplicated(["endpoint","method","split"]).any():
        raise ValueError("Duplicate evaluation row.")
    summary = all_scores.drop(columns="split").groupby(["endpoint","method"]).mean(numeric_only=True).reset_index()
    summary["ap_rank"] = summary.groupby("endpoint").average_precision.rank(method="min",ascending=False).astype(int)
    local_curve = pd.concat(curves).groupby(["method","fdp"],as_index=False).tpr.mean()
    for old,new in [("cdse_ridge","ridge"),("no_change","no_change")]:
        expected = reference.loc[reference.method.eq(old)].sort_values("fdp").tpr
        observed = local_curve.loc[local_curve.method.eq(new)].sort_values("fdp").tpr
        np.testing.assert_allclose(expected,observed,atol=1e-12,rtol=0)
    ref = reference.loc[~reference.method.isin(["no_change","cdse_ridge"]),["method","fdp","tpr"]]
    curve = pd.concat([ref,local_curve],ignore_index=True)
    curve["rank"] = curve.groupby("fdp").tpr.rank(ascending=False,method="min").astype(int)
    contrast = [retrieval_contrasts([b for b in blocks if b["endpoint"]==ep])
                for ep in ("published","concordant","second_only")]
    return {"summary":summary.sort_values(["endpoint","ap_rank"]),"splits":all_scores,
            "recall":curve.sort_values(["fdp","rank","method"]), "contrasts":pd.concat(contrast),
            "checks":pd.DataFrame(checks),"measurements":pd.DataFrame(metadata),
            "top100":pd.concat(top,ignore_index=True),"pair-counts":pd.DataFrame(details)}
