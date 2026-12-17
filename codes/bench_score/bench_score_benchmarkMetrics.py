import numpy as np


def benchmark_metrics(predicted, observed, control):
    """Score each pair by expression distance and correlation after subtracting the control."""
    if predicted.shape != observed.shape or predicted.ndim != 2 or control.shape != predicted.shape[1:]:
        raise ValueError("Expected aligned pair-by-gene profiles and a single control vector.")
    if not all(np.isfinite(v).all() for v in (predicted, observed, control)):
        raise ValueError("Incomplete benchmark profiles.")
    lhs, rhs = predicted - control, observed - control
    lhs -= lhs.mean(axis=1, keepdims=True)
    rhs -= rhs.mean(axis=1, keepdims=True)
    denominator = np.linalg.norm(lhs, axis=1) * np.linalg.norm(rhs, axis=1)
    pearson = np.divide((lhs * rhs).sum(axis=1), denominator, out=np.full(len(lhs), np.nan), where=denominator > 0)
    return np.linalg.norm(predicted - observed, axis=1), pearson
