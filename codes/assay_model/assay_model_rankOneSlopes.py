import numpy as np
from scipy.optimize import minimize_scalar

from ..fit_ridge_fold import RIDGE_PENALTY


def rank_one_slopes(features, residual, params):
    """Profile out parent coefficients and fit one common two-score direction on training pairs."""
    means, divisor, intercept, _ = params
    z = ((features-means)/divisor).transpose(1, 0, 2)
    xt = z.transpose(0, 2, 1)
    gram = xt @ z / len(features) + RIDGE_PENALTY*np.eye(z.shape[-1])
    rhs = (xt @ (residual-intercept).T[..., None]) / len(features)
    private = np.linalg.solve(gram[:, :-2, :-2], np.concatenate((rhs[:, :-2], gram[:, :-2, -2:]), axis=2))
    b0, cross = private[:, :, 0], private[:, :, 1:]
    schur = gram[:, -2:, -2:] - gram[:, -2:, :-2] @ cross
    target = rhs[:, -2:, 0] - np.einsum("pij,pj->pi", gram[:, -2:, :-2], b0)

    # For a common unit vector u, each readout has a single amplitude (u' target)/(u' Schur u).
    angle_step = np.pi/720
    angles = np.arange(720) * angle_step
    vectors = np.stack((np.cos(angles), np.sin(angles)), axis=-1)
    scores = ((vectors @ target.T)**2 / np.einsum("ai,pij,aj->ap", vectors, schur, vectors)).sum(axis=1)
    best = angles[np.argmax(scores)]

    def objective(angle):
        direction = np.array([np.cos(angle), np.sin(angle)])
        return -np.sum((target @ direction)**2 / np.einsum("i,pij,j->p", direction, schur, direction))

    refined = minimize_scalar(objective, bounds=(best-angle_step, best+angle_step), method="bounded",
                              options={"xatol": 1e-12})
    u = np.array([np.cos(refined.x), np.sin(refined.x)])
    amplitude = (target @ u) / np.einsum("i,pij,j->p", u, schur, u)
    observed = amplitude[:, None]*u
    return np.concatenate((b0-np.einsum("pij,pj->pi", cross, observed), observed), axis=1)
