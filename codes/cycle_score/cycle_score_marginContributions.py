import numpy as np


def margin_contributions(margins, weights):
    """Allocate the equally weighted group mean and its paired bootstrap variance to programs."""
    n_pairs, n_programs, n_budgets = margins.shape
    draws = (weights @ margins.reshape(n_pairs, -1)).reshape(-1, n_programs, n_budgets)
    group_draw = draws.mean(axis=1)
    centered = draws - draws.mean(axis=0)
    group_centered = group_draw - group_draw.mean(axis=0)
    covariances = (centered * group_centered[:, None]).sum(axis=0) / ((len(draws) - 1) * n_programs)
    variance = group_draw.var(axis=0, ddof=1)
    shares = np.divide(100 * covariances, variance, out=np.full_like(covariances, np.nan), where=variance > 0)
    np.testing.assert_allclose(covariances.sum(axis=0), variance, atol=1e-14, rtol=1e-9)
    return margins.mean(axis=0) / n_programs, shares, np.sqrt(variance)
