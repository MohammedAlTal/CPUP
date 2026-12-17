import unittest

import numpy as np
from scipy.linalg import block_diag

from cdse_panel.cross_panel_graph.slopes_path import slopes_path
from cdse_panel.cross_panel_graph_edges import signed_laplacian
from cdse_panel.family_models.ridge_coefficients import ridge_coefficients
from cdse_panel.fit_ridge_fold import RIDGE_PENALTY


class CrossPanelGraphSolverTest(unittest.TestCase):
    def test_block_elimination_matches_joint_normal_equations(self):
        rng = np.random.default_rng(434)
        n_pairs, n_programs, n_features = 25, 5, 11
        features = rng.normal(size=(n_pairs, n_programs, n_features))
        features[:, :, -2:] = rng.normal(size=(n_pairs, 1, 2))
        features[:, 0, 0] = 1.
        residual = rng.normal(size=(n_pairs, n_programs))
        adjacency = np.zeros((n_programs, n_programs))
        adjacency[0, 1], adjacency[1, 3], adjacency[2, 1] = -.4, .7, -.2
        laplacian = signed_laplacian(adjacency + adjacency.T)
        grid = np.array([0., .1, 10.])
        center, divisor, intercept, paths = slopes_path(features, residual, laplacian[None], grid)
        ordinary = ridge_coefficients(features, residual)
        for computed, reference in zip((center, divisor, intercept, paths[0, 0]), ordinary):
            np.testing.assert_allclose(computed, reference, atol=1e-12, rtol=1e-12)

        local = ((features-center)/divisor).transpose(1, 0, 2)
        target = (residual-intercept).T
        blocks = [x.T @ x / n_pairs + RIDGE_PENALTY*np.eye(n_features) for x in local]
        rhs = np.concatenate([x.T @ y/n_pairs for x, y in zip(local, target)])
        selected = np.diag([0.]*(n_features-2) + [1., 1.])
        for idx, strength in enumerate(grid):
            direct = np.linalg.solve(block_diag(*blocks) + strength*np.kron(laplacian, selected), rhs)
            np.testing.assert_allclose(paths[0, idx].ravel(), direct, atol=1e-11, rtol=1e-11)

    def test_direction_and_isolated_program(self):
        x = np.random.default_rng(335).normal(size=(28, 1, 3)).repeat(3, axis=1)
        y = x[:, :, -1] * [2., .5, 4.]
        grid = np.array([0., 10.])
        for sign in (1., -1.):
            adjacency = np.array([[0., sign, 0.], [sign, 0., 0.], [0., 0., 0.]])
            paths = slopes_path(x, y, signed_laplacian(adjacency)[None], grid)[3][0]
            disagreement = np.abs(paths[:, 0, -1] - sign*paths[:, 1, -1])
            self.assertLess(disagreement[1], disagreement[0])
            np.testing.assert_allclose(paths[0, 2], paths[1, 2], atol=1e-12)
