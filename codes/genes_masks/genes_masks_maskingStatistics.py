import numpy as np
import pandas as pd


def masking_statistics(sample):
    """Re-rank sampled targets and evaluate program recovery and all six relationships per arm."""
    # Axes are sample, RNA or one of five readouts, program, target.
    flat = sample.reshape(-1, sample.shape[-1])
    ranked = pd.DataFrame(flat).rank(axis=1, method="average").to_numpy(copy=True).reshape(sample.shape)
    ranked -= ranked.mean(axis=-1, keepdims=True)
    norm = np.linalg.norm(ranked, axis=-1, keepdims=True)
    if not np.isfinite(norm).all() or (norm == 0).any():
        raise ValueError("A program is constant or missing in the resampled targets.")
    ranked /= norm
    left, right = np.triu_indices(4, 1)
    edges = (ranked @ ranked.swapaxes(-1, -2))[:, :, left, right]
    return {
        "absolute_edge_gap": np.abs(edges[:, 1:] - edges[:, :1]),
        "signed_edge_rho": edges[:, 1:],
        "shift_spearman": (ranked[:, 1:] * ranked[:, :1]).sum(axis=-1),
        "shift_mae": np.abs(sample[:, 1:] - sample[:, :1]).mean(axis=-1),
    }
