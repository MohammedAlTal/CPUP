import numpy as np


def sherlock_contrast(observed, predictions, seed=4548, draws=10000):
    """Resample pairs together and recompute both pooled correlations from their weighted moments."""
    n, genes = observed.shape
    if n != 22 or genes != 3270 or set(predictions) != {"cdse_ridge", "additive_model"}:
        raise ValueError("The local comparison requires two complete predictions on the same 22 pairs.")
    sampled = np.random.default_rng(seed).integers(n, size=(draws, n))
    counts = np.stack([np.sum(sampled == k, axis=1) for k in range(n)], axis=1)
    weights = np.vstack([np.ones(n), counts, 1 - np.eye(n)])
    size = weights.sum(1) * genes
    estimates = {}
    for method, forecast in predictions.items():
        moments = np.stack([observed, forecast, observed ** 2, forecast ** 2, observed * forecast])
        mx, my, xx, yy, xy = moments.sum(axis=2) @ weights.T / size
        estimates[method] = (xy - mx * my) / np.sqrt((xx - mx ** 2) * (yy - my ** 2))
        if not np.isclose(estimates[method][0], np.corrcoef(observed.ravel(), forecast.ravel())[0, 1],
                          rtol=0, atol=1e-12):
            raise ValueError("Weighted and direct pooled correlation disagree.")
    change = estimates["cdse_ridge"] - estimates["additive_model"]
    return {"seed": seed, "draws": draws, "ridge_minus_addition": float(change[0]),
            "pair_bootstrap_95": np.quantile(change[1:draws + 1], [.025, .975]).tolist(),
            "omit_one_pair_range": [float(change[-n:].min()), float(change[-n:].max())]}
