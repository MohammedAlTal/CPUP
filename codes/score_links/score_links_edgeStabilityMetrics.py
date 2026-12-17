import numpy as np
import pandas as pd


def edge_stability_metrics(samples: np.ndarray) -> dict[str, np.ndarray]:
    """Re-rank resampled targets and compute marginal, conditional and cross-half correlations."""
    # Axes are draw, source (RNA, PCA, scGPT, RNA A, RNA B), program and target.
    rows = samples.reshape(-1, samples.shape[-1])
    ranks = pd.DataFrame(rows).rank(axis=1, method="average").to_numpy(copy=True).reshape(samples.shape)
    ranks -= ranks.mean(axis=-1, keepdims=True)
    norms = np.linalg.norm(ranks, axis=-1, keepdims=True)
    if np.any(norms == 0):
        raise ValueError("A resampled program has no rank variation.")
    ranks /= norms
    correlations = ranks @ ranks.swapaxes(-1, -2)
    precision = np.linalg.inv(correlations[:, :3])
    scale = np.sqrt(precision.diagonal(axis1=-2, axis2=-1))
    partial = -precision / (scale[..., :, None] * scale[..., None, :])
    left, right = np.triu_indices(samples.shape[2], 1)
    metrics = {}
    for index, name in enumerate(("rna", "pca", "scgpt", "half_a", "half_b")):
        metrics[name] = correlations[:, index, left, right]
        if index < 3:
            metrics[f"partial_{name}"] = partial[:, index, left, right]
    for method in ("pca", "scgpt"):
        metrics[f"{method}_minus_rna"] = metrics[method] - metrics["rna"]
        metrics[f"partial_{method}_minus_rna"] = metrics[f"partial_{method}"] - metrics["partial_rna"]
    cross = ranks[:, 3] @ ranks[:, 4].swapaxes(-1, -2)
    metrics["rna_ab"] = cross[:, left, right]
    metrics["rna_ba"] = cross[:, right, left]
    metrics["rna_opposite"] = (metrics["rna_ab"] + metrics["rna_ba"]) / 2
    metrics["rna_same"] = (metrics["half_a"] + metrics["half_b"]) / 2
    metrics["same_minus_opposite"] = metrics["rna_same"] - metrics["rna_opposite"]
    return metrics
