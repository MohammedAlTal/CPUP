import numpy as np
from sklearn.decomposition import NMF
from threadpoolctl import threadpool_limits


def fit_control_factors(log_cpm, indices, seed):
    """Find ten nonnegative expression patterns in the most variable genes of these control cells."""
    selected = log_cpm[indices]
    means = np.asarray(selected.mean(axis=0)).ravel()
    variances = np.asarray(selected.power(2).mean(axis=0)).ravel() - means**2
    features = np.argsort(-variances, kind="stable")[:2000]
    model = NMF(n_components=10, init="nndsvda", solver="cd", tol=0.0003,
                max_iter=1000, random_state=seed)
    with threadpool_limits(limits=2):
        model.fit(np.ascontiguousarray(selected[:, features].toarray()))
    loadings = np.zeros((model.n_components, selected.shape[1]), dtype=np.float64)
    loadings[:, features] = model.components_
    if (loadings > 0).sum(axis=1).min() < 25:
        raise ValueError("A control factor has fewer than 25 positive loadings.")
    return loadings, model.n_iter_
