import numpy as np
from scipy.linalg import block_diag

from ..fit_ridge_fold import RIDGE_PENALTY


def slopes_path(features, residual, laplacians, strengths):
    """Eliminate nine private coefficients, solve the signed graph system for two shared inputs, then back-substitute."""
    center = features.mean(axis=0)
    constant = np.ptp(features, axis=0) == 0
    center[constant] = features[0][constant]
    spread = features.std(axis=0)
    divisor = np.where(constant | (spread == 0), 1., spread)
    z = ((features - center) / divisor).transpose(1, 0, 2)
    intercept = residual.mean(axis=0)
    design = z.transpose(0, 2, 1)
    gram = design @ z / len(features) + RIDGE_PENALTY * np.eye(z.shape[-1])
    rhs = (design @ (residual - intercept).T[..., None]) / len(features)
    common = 2
    p = residual.shape[1]
    private_solve = np.linalg.solve(gram[:, :-common, :-common],
                                    np.concatenate((rhs[:, :-common], gram[:, :-common, -common:]), axis=-1))
    private_rhs, private_cross = private_solve[:, :, 0], private_solve[:, :, 1:]
    cross = gram[:, -common:, :-common]
    reduced = block_diag(*(gram[:, -common:, -common:] - cross @ private_cross))
    reduced_rhs = (rhs[:, -common:, 0] - np.einsum("pij,pj->pi", cross, private_rhs)).ravel()
    coupled = np.kron(laplacians, np.eye(common))
    share = np.linalg.solve(reduced + coupled[:, None] * strengths[None, :, None, None],
                            reduced_rhs[:, None])[..., 0].reshape(len(laplacians), len(strengths), p, common)
    private = private_rhs - np.einsum("pdc,glpc->glpd", private_cross, share)
    return center, divisor, intercept, np.concatenate((private, share), axis=-1)
