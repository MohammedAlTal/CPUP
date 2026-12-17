import numpy as np
from sklearn.metrics import average_precision_score

from .benchmark_recall import benchmark_recall


def retrieval_metrics(labels, residual, additive, scores, sign):
    """Score all ranks with tied thresholds and report literal counts at the fixed budget."""
    if scores.shape != labels.shape or not np.isfinite(scores).all() or not labels.any():
        raise ValueError("Need finite scores and at least one labeled response.")
    ranked = np.argsort(-scores.ravel(),kind="stable")
    truth = labels.ravel()[ranked]
    tp = np.cumsum(truth)
    fdp = 1-tp/np.arange(1,len(tp)+1)
    prefix = np.r_[np.diff(scores.ravel()[ranked])!=0,True]
    first = ranked[:100]
    hit = first[truth[:100]]
    direction = np.sign(residual.ravel()[hit])
    same = (sign.ravel()[hit]==direction).sum() if sign.any() else np.nan
    reinforces = (direction*additive.ravel()[hit]>0).sum()
    curve = benchmark_recall(scores,labels)
    pair_ap = [average_precision_score(y,x) for y,x in zip(labels,scores,strict=True) if y.any()]
    result = dict(pairs=len(labels),positives=int(labels.sum()),prevalence=labels.mean(),
                  average_precision=average_precision_score(labels.ravel(),scores.ravel()),
                  positive_pairs=len(pair_ap),within_pair_ap=np.mean(pair_ap),
                  hits100=len(hit),precision100=len(hit)/100,distinct_pairs100=len(set(first//labels.shape[1])),
                  hit_pairs100=len(set(hit//labels.shape[1])),direction_correct100=same,
                  reinforces100=reinforces,opposes100=(direction*additive.ravel()[hit]<0).sum(),
                  boundary_tie=scores.ravel()[ranked[99]]==scores.ravel()[ranked[100]])
    for level in (10,20,50):
        result[f"recall{level}"] = curve[level]
        result[f"attainable{level}"] = tp[(fdp<=level/100+1e-14)&prefix].max(initial=0)/labels.sum()
    return result,curve,first
