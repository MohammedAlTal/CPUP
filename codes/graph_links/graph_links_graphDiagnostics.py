import numpy as np


def graph_diagnostics(real, rewired):
    """Verify the matched graph constraints and report actual signed and unsigned edge turnover."""
    if real.shape != rewired.shape or not np.array_equal(rewired, rewired.T) or rewired.diagonal().any():
        raise ValueError("Invalid rewired adjacency.")
    for sign in [-1, 1]:
        if not np.array_equal((real * sign > 0).sum(axis=1), (rewired * sign > 0).sum(axis=1)):
            raise ValueError("A null graph changed a node's signed degree.")
    triangle = np.triu_indices_from(real, k=1)
    weights = real[triangle]
    null_weights = rewired[triangle]
    if not np.array_equal(np.sort(weights), np.sort(null_weights)):
        raise ValueError("A null graph changed the signed edge-weight inventory.")
    present = weights != 0
    overlap = present & (null_weights != 0)
    count = int(present.sum())
    retained = int(overlap.sum())
    same_sign = int((overlap & (np.sign(weights) == np.sign(null_weights))).sum())
    return {"n_edges": count, "n_positive": int((weights > 0).sum()), "n_negative": int((weights < 0).sum()),
            "same_edge_any_sign": retained, "same_edge_same_sign": same_sign,
            "topology_turnover": 1 - retained / count if count else 0.,
            "signed_turnover": 1 - same_sign / count if count else 0.}
