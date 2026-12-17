import numpy as np
import pandas as pd


def graph_neighbors(measured, draws):
    """Rank training doubles and count the strongest neighbors across paired cell resamples."""
    if measured.ndim != 2 or measured.shape[1] != 4 or draws.shape[1:] != measured.shape:
        raise ValueError("Expected training pairs by four programs and aligned resamples.")
    values = np.concatenate((measured[None], draws)).transpose(0, 2, 1)
    flat = values.reshape(-1, len(measured))
    ranks = pd.DataFrame(flat).rank(axis=1, method="average").to_numpy(copy=True).reshape(values.shape)
    ranks -= ranks.mean(axis=2, keepdims=True)
    norms = np.linalg.norm(ranks, axis=2, keepdims=True)
    if not np.isfinite(norms).all() or (norms == 0).any():
        raise ValueError("A training program has undefined rank variation.")
    ranks /= norms
    rho = ranks @ ranks.swapaxes(1, 2)
    strength = np.abs(rho)
    strength[:, np.arange(4), np.arange(4)] = -1
    choice = np.argmax(strength, axis=2)
    votes = np.eye(4)[choice[1:]].mean(axis=0)
    return rho[0], choice[0], votes
