import numpy as np
import pandas as pd


def crossed_edges(half_a, half_b, pairs, programs):
    """Correlate A-to-B ranks across matched gene pairs in both directions for every program pair."""
    normalized = []
    for frame in (half_a, half_b):
        aligned = frame.reindex(index=pairs, columns=programs)
        if not np.isfinite(aligned.to_numpy()).all():
            raise ValueError("A network requires complete, finite measurements for the fixed pairs and programs.")
        ranks = aligned.rank(axis=0).to_numpy()
        ranks -= ranks.mean(axis=0)
        norms = np.linalg.norm(ranks, axis=0)
        normalized.append(np.divide(ranks, norms, out=np.full_like(ranks, np.nan), where=norms > 0))
    corr = normalized[0].T @ normalized[1]
    i, j = np.triu_indices(len(programs), 1)
    return pd.DataFrame({"program_a": programs[i], "program_b": programs[j],
                         "rho_ab": corr[i, j], "rho_ba": corr[j, i]})
