import numpy as np
from scipy import sparse
from sklearn.utils.sparsefuncs import inplace_csr_row_scale


def normalize_pca_counts(counts: sparse.spmatrix) -> sparse.csr_matrix:
    """Scale each cell to 10,000 common-background counts and take log1p on its nonzeros."""
    expression = sparse.csr_matrix(counts, dtype=np.float64, copy=True)
    if not np.isfinite(expression.data).all() or (expression.data < 0).any():
        raise ValueError("Expression counts must be finite and nonnegative.")
    totals = np.asarray(expression.sum(axis=1)).ravel()
    if (totals <= 0).any():
        raise ValueError("Every sampled cell needs positive counts on the common gene background.")
    inplace_csr_row_scale(expression, 10_000.0 / totals)
    np.log1p(expression.data, out=expression.data)
    return expression
