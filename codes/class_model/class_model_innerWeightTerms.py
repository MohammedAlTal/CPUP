import numpy as np
import pandas as pd

from ..fit_ensemble_weights import fit_ensemble_weights


def inner_weight_terms(scope, folds, cache, base, target):
    """Collect pair-fold inner predictions and split-half discrepancies before fitting v1 mixture weights."""
    train = (folds > 0) & (folds != scope)
    sums = np.zeros((6, target.shape[1]))
    consumed = np.zeros(len(folds), dtype=int)
    for inner in np.unique(folds[train]):
        key = tuple(sorted(x for x in (scope, inner) if x))
        prediction = cache[key]
        belongs = folds[prediction["rows"]] == inner
        idx = prediction["rows"][belongs]
        consumed[idx] += 1
        q = prediction["q"][belongs]
        r = target[idx] - base[0, idx, :, 0]
        qd = prediction["q_diff"][:, belongs]
        ad = base[1::2, :, :, 0][:, idx] - base[2::2, :, :, 0][:, idx]
        sums += np.stack([(r*r).sum(axis=0), (q*r).sum(axis=0), (q*q).sum(axis=0),
                          (ad*ad).mean(axis=0).sum(axis=0), (ad*qd).mean(axis=0).sum(axis=0),
                          (qd*qd).mean(axis=0).sum(axis=0)])
    if not np.array_equal(consumed, train.astype(int)):
        raise ValueError("Each outer-training pair must supply one inner held-out forecast.")
    names = ["sum_r2","sum_qr","sum_q2","sum_half_addition_diff2","sum_half_addition_correction_diff",
             "sum_half_correction_diff2"]
    return fit_ensemble_weights(pd.DataFrame(dict(zip(names, sums))).assign(n_train_pairs=int(train.sum())))
