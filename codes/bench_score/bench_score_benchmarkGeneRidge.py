import numpy as np

from .ensemble_parent_features import ensemble_parent_features
from .fit_ridge_fold import fit_ridge_fold


def benchmark_gene_ridge(train_a, train_b, train_observed, query_a, query_b):
    """Reuse the fixed v1 correction separately for every gene, with no query outcomes."""
    if train_a.shape != train_b.shape or train_a.shape != train_observed.shape:
        raise ValueError("Training parent and outcome matrices must align.")
    if query_a.shape != query_b.shape or train_a.shape[1] != query_a.shape[1]:
        raise ValueError("Training and query genes must align.")
    train = ensemble_parent_features(train_a, train_b)
    query = ensemble_parent_features(query_a, query_b)
    residual = train_observed - train[:, :, 0]
    forecast = query[:, :, 0].copy()
    for column in range(forecast.shape[1]):
        delta, _ = fit_ridge_fold(train[:, column], residual[:, column], query[:, column])
        forecast[:, column] += delta
    return forecast
