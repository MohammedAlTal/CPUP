import numpy as np
from sklearn.metrics import average_precision_score


def retrieval_bootstrap_ap(labels, scores, weights):
    """Evaluate tied-score average precision exactly under whole-pair multiplicities."""
    # Store counts at positive score thresholds, omitting ranks with zero recall increment.
    cutoffs = np.unique(-scores[labels])
    locations = np.searchsorted(cutoffs, -scores)
    bins = len(cutoffs)+1
    index = (locations + bins*np.arange(len(scores))[:,None]).ravel()
    all_counts = np.bincount(index,minlength=bins*len(scores)).reshape(len(scores),bins)[:,:-1]
    hit_counts = np.bincount(index[labels.ravel()],minlength=bins*len(scores)).reshape(len(scores),bins)[:,:-1]
    if weights.shape[1]!=len(scores) or len(cutoffs)==0:
        raise ValueError("Expected pair weights and a nonempty reference.")
    total = np.cumsum(all_counts,axis=1).astype(float)
    hit = hit_counts.astype(float)
    ap = []
    for start in range(0,len(weights),100):
        w = weights[start:start+100]
        added, size = w @ hit, w @ total
        precision = np.cumsum(added, axis=1) / np.maximum(size,1)
        count = added.sum(axis=1)
        ap.append((precision*added).sum(axis=1) / np.where(count>0,count,np.nan))
    values = np.concatenate(ap)
    if not np.isclose(values[0], average_precision_score(labels.ravel(),scores.ravel()),atol=1e-11,rtol=0):
        raise ValueError("Weighted AP implementation and independent score disagree.")
    return values
