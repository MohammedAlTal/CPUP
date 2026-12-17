import numpy as np

from .fit_ridge_fold import RIDGE_PENALTY


def replication_sum_only(train, observed, query):
    """Fit a ridge correction to the sum alone with one training-standardized slope per endpoint."""
    center = train.mean(axis=0)
    x = train - center
    residual = observed - train
    denom = (1 + RIDGE_PENALTY) * (x*x).sum(axis=0)
    slope = np.divide((x*residual).sum(axis=0), denom, out=np.zeros_like(center), where=np.ptp(train,axis=0)>0)
    return query + residual.mean(axis=0) + (query-center)*slope
