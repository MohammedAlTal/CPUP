import unittest

import numpy as np

from cdse_panel.cross_panel_graph.scope_paths import scope_paths
from cdse_panel.cross_panel_graph_edges import graph_bank, graph_diagnostics, signed_laplacian
from cdse_panel.cross_panel_graph_edges.cross_half_graph import cross_half_graph
from cdse_panel.cross_panel_graph_edges.rewire_signed import rewire_signed


class TestCrossPanelEdges(unittest.TestCase):
    def test_view_swap_and_signs(self):
        rng = np.random.default_rng(717)
        halves = rng.normal(size=(2, 45, 6))
        signal = np.linspace(-1, 1, 45)
        halves[:, :, 0] = signal
        halves[:, :, 1] = 10 * signal + 3
        halves[:, :, 2] = -signal
        halves[:, :, 3] = 1  # constant marker score
        eligible = ~np.eye(6, dtype=bool)
        eligible[1, 2] = eligible[2, 1] = False
        graph = cross_half_graph(halves, eligible)
        np.testing.assert_allclose(graph, cross_half_graph(halves[::-1], eligible))
        np.testing.assert_allclose(graph, graph.T)
        self.assertGreater(graph[0, 1], .999)
        self.assertLess(graph[0, 2], -.999)
        self.assertEqual(graph[1, 2], 0)
        self.assertEqual(np.count_nonzero(graph[3]), 0)
        self.assertEqual(np.count_nonzero(graph.diagonal()), 0)

    def test_signed_degree_weight_inventory_and_turnover(self):
        n = 20
        eligible = ~np.eye(n, dtype=bool)
        real = np.zeros((n, n))
        for i in range(n):
            for hop, sign in [(1, 1), (3, -1)]:
                j = (i + hop) % n
                real[i, j] = real[j, i] = sign * (i + 1) / n
            j = (i + 5) % n
            eligible[i, j] = eligible[j, i] = False
        for seed in range(5):
            null = rewire_signed(real, eligible, seed)
            np.testing.assert_array_equal(null, rewire_signed(real, eligible, seed))
            summary = graph_diagnostics(real, null)
            self.assertGreater(summary["topology_turnover"], .15)
            self.assertFalse(np.any(null[~eligible]))
            lap = signed_laplacian(null)
            self.assertAlmostEqual(lap.diagonal().mean(), 1.)
            self.assertGreaterEqual(np.linalg.eigvalsh(lap).min(), -1e-12)

    def test_omitted_fold_cannot_change_graph_or_fitted_path(self):
        rng = np.random.default_rng(895)
        folds = np.repeat(np.arange(1, 6), 6)
        held = np.isin(folds, (2, 4))
        residual = rng.normal(size=(2, 30, 7))
        eligible = ~np.eye(7, dtype=bool)
        strengths = np.array([0., .1, 1.])
        features = [rng.normal(size=(1, 30, 7, 11)) for _ in range(2)]
        truth = [rng.normal(size=(30, 7)) for _ in range(2)]
        programs = np.array([f"program_{i}" for i in range(7)])
        args = (folds, (2, 4), residual, eligible, [52], strengths, features, truth, programs)
        initial_fits, initial_checks, _ = scope_paths(*args)
        residual[:, held] = rng.normal(1000, 9, (2, held.sum(), 7))
        for view, y in zip(features, truth):
            view[:, held] += 200
            y[held] -= 100
        changed_fits, changed_checks, _ = scope_paths(*args)
        self.assertEqual(changed_checks, initial_checks)
        for original, changed in zip(initial_fits, changed_fits):
            for before, after in zip(original, changed):
                np.testing.assert_array_equal(before, after)

    def test_no_edges_and_no_feasible_swaps(self):
        eligible = ~np.eye(4, dtype=bool)
        graph = graph_bank(np.zeros((2, 7, 4)), eligible, [4, 5])
        self.assertEqual(graph.shape, (3, 4, 4))
        np.testing.assert_array_equal(signed_laplacian(graph[0]), 0.)
        star = np.zeros((4, 4))
        star[0, 1:] = star[1:, 0] = 0.25
        np.testing.assert_array_equal(rewire_signed(star, eligible, 55), star)


if __name__ == "__main__":
    unittest.main()
