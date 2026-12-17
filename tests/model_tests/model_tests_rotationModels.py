import unittest

import numpy as np

from cdse_panel.family_models.ridge_coefficients import ridge_coefficients
from cdse_panel.fit_ridge_fold import RIDGE_PENALTY
from cdse_panel.rotation_models.fit_orientation import fit_orientation
from cdse_panel.rotation_models.rank_one_slopes import rank_one_slopes


class RotationModels(unittest.TestCase):
    def test_held_truth_cannot_change_predictions_or_choice_scores(self):
        rng = np.random.default_rng(434)
        folds = np.tile(np.arange(1, 6), 6)
        base = rng.normal(size=(21, len(folds), 5, 3))
        extra = rng.normal(size=(21, len(folds), 8))
        extra[:, :, -2:] = extra[0, :, -2:]
        truth = rng.normal(size=(len(folds), 5))
        poisoned = truth.copy()
        poisoned[folds == 2] += 1000*rng.normal(size=poisoned[folds == 2].shape)
        first = fit_orientation(base, extra, truth, folds, True, True)
        second = fit_orientation(base, extra, poisoned, folds, True, True)
        for model in first[0]:
            np.testing.assert_array_equal(first[0][model][folds == 2], second[0][model][folds == 2])
            np.testing.assert_array_equal(first[1][2][model], second[1][2][model])

    def test_profiled_rank_one_matches_direct_ridge_in_its_shared_direction(self):
        rng = np.random.default_rng(296)
        n, p, d = 35, 9, 8
        x = rng.normal(size=(n,p,d))
        x[:, :, -2:] = x[:, :1, -2:]
        y = rng.normal(size=(n,p))
        params = ridge_coefficients(x, y)
        beta = rank_one_slopes(x, y, params)
        _, s, vt = np.linalg.svd(beta[:, -2:], full_matrices=False)
        self.assertLess(s[1], 1e-12)
        z = (x-params[0])/params[1]
        for j in range(p):
            u = vt[0]
            projected = np.column_stack((z[:,j,:-2], z[:,j,-2:]@u))
            normalized = projected.T@projected/n + RIDGE_PENALTY*np.eye(d-1)
            fit = np.linalg.solve(normalized, projected.T@(y[:,j]-y[:,j].mean())/n)
            np.testing.assert_allclose(np.r_[fit[:-1],fit[-1]*u], beta[j], atol=1e-10)
        r2 = np.mean((y-params[2]-np.einsum("npd,pd->np",z,params[3]))**2)+RIDGE_PENALTY*np.mean((params[3]**2).sum(axis=1))
        r1 = np.mean((y-params[2]-np.einsum("npd,pd->np",z,beta))**2)+RIDGE_PENALTY*np.mean((beta**2).sum(axis=1))
        self.assertGreaterEqual(r1+1e-12, r2)
