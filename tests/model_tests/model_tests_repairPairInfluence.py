import itertools
import unittest

import numpy as np

from cdse_panel.repair_pair_influence.pair_components import pair_components


class RepairPairInfluence(unittest.TestCase):
    def test_components_match_exhaustive_stratified_bootstrap_and_all_omissions(self):
        program = np.array([3., 1., 8., 9., 4.])
        group = np.array([1., 7., 3., 4., 3.])
        folds = np.array([1, 1, 2, 2, 2])
        results = pair_components(program, group, folds, n_programs=7)
        # Enumerate every possible held-out pair resample within each stratum.
        all_draws = np.array([a + b for a in itertools.product([0, 1], repeat=2)
                              for b in itertools.product([2, 3, 4], repeat=3)])
        sampled_program = program[all_draws].mean(axis=1)
        sampled_group = group[all_draws].mean(axis=1)
        np.testing.assert_allclose(results["variance_component"].sum(), np.var(sampled_program))
        np.testing.assert_allclose(results["group_cov_component"].sum(),
                                   np.cov(sampled_program, sampled_group, ddof=0)[0, 1] / 7)
        np.testing.assert_allclose(results["variance_share_pct"].sum(), 100)
        self.assertLess(results["group_cov_component"][0], 0)
        for pair in range(len(folds)):
            indices = [np.flatnonzero((folds == f) & (np.arange(len(folds)) != pair)) for f in (1, 2)]
            for values, key in [(program, "program"), (group, "group")]:
                first = [values[list(ix)].mean() for ix in itertools.product(indices[0], repeat=len(indices[0]))]
                second = [values[list(ix)].mean() for ix in itertools.product(indices[1], repeat=len(indices[1]))]
                samples = [0.4 * a + 0.6 * b for a, b in itertools.product(first, second)]
                self.assertAlmostEqual(results[f"omission_{key}_margin"][pair], np.mean(samples))
                self.assertAlmostEqual(results[f"omission_{key}_se"][pair], np.std(samples))

    def test_foldwise_constant_scores_have_zero_variance(self):
        folds = np.array([1, 1, 1, 2, 2])
        program = np.where(folds == 1, .1, .4)
        group = np.where(folds == 1, 9.1, -2.3)
        results = pair_components(program, group, folds, n_programs=7)
        np.testing.assert_array_equal(results["variance_component"], 0)
        self.assertTrue(np.isnan(results["variance_share_pct"]).all())
        self.assertTrue(np.isnan(results["group_cov_share_pct"]).all())
        np.testing.assert_array_equal(results["omission_program_se"], 0)
