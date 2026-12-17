import numpy as np
import pandas as pd

from ..fit_ensemble_weights import fit_ensemble_weights


def inner_ensemble(outer, folds, side, x, target, caches, graph, strength):
    """Refit the repeatability weights from the selected graph's inner held-out corrections and ten parent splits."""
    sums = np.zeros((6, target.shape[1]))
    consumed = np.zeros(len(folds), dtype=int)
    for inner in sorted(set(folds) - {outer}):
        rows = folds == inner
        key = tuple(sorted((outer, inner)))
        center, divisor, intercept, paths = caches[key][side]
        slopes = paths[graph, strength] / divisor
        features = x[0, rows]
        q = intercept + np.einsum("npd,pd->np", features-center, slopes)
        residual = target[rows] - features[:, :, 0]
        delta = x[1::2, rows] - x[2::2, rows]
        half_add = delta[:, :, :, 0]
        half_q = np.einsum("snpd,pd->snp", delta, slopes)
        sums += np.stack([(residual**2).sum(axis=0), (q*residual).sum(axis=0), (q*q).sum(axis=0),
                          (half_add**2).mean(axis=0).sum(axis=0), (half_add*half_q).mean(axis=0).sum(axis=0),
                          (half_q**2).mean(axis=0).sum(axis=0)])
        consumed[rows] += 1
    if not np.array_equal(consumed, (folds != outer).astype(int)):
        raise ValueError("Every outer training pair must supply exactly one inner forecast.")
    names = ["sum_r2", "sum_qr", "sum_q2", "sum_half_addition_diff2", "sum_half_addition_correction_diff",
             "sum_half_correction_diff2"]
    terms = pd.DataFrame(dict(zip(names, sums))).assign(n_train_pairs=int(consumed.sum()))
    return fit_ensemble_weights(terms).repeatability_weight.to_numpy()
