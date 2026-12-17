import numpy as np


def cross_half_graph(residual_halves, eligible):
    """Keep strong sign-consistent cross-half links nominated by either endpoint."""
    residuals = np.asarray(residual_halves, dtype=float)
    if residuals.ndim != 3 or residuals.shape[0] != 2 or residuals.shape[1] < 4:
        raise ValueError("Expected two views of at least four training pairs.")
    n_programs = residuals.shape[2]
    eligible = np.asarray(eligible, dtype=bool)
    if (eligible.shape != (n_programs, n_programs) or not np.array_equal(eligible, eligible.T)
            or eligible.diagonal().any() or not np.isfinite(residuals).all()):
        raise ValueError("Invalid program eligibility mask or training residuals.")

    centered = residuals - residuals.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(centered, axis=1, keepdims=True)
    unit = np.divide(centered, norms, out=np.zeros_like(centered), where=norms > 0)
    forward = unit[0].T @ unit[1]
    reverse = forward.T
    mean = (forward + reverse) / 2
    candidate = eligible & (forward * reverse > 0) & (np.abs(mean) >= .20)
    strength = np.where(candidate, np.minimum(np.abs(forward), np.abs(reverse)), 0.0)

    # Resolve equal strengths in frozen program order before taking the union of neighbors.
    strongest = np.argsort(-strength, axis=1, kind="stable")[:, :2]
    chosen = np.zeros_like(candidate)
    np.put_along_axis(chosen, strongest, True, axis=1)
    return np.where(chosen | chosen.T, np.sign(mean) * strength, 0.0)
