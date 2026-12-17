import unittest

import numpy as np
import pandas as pd

from cdse_panel.coresponse_attribution.max_statistic import max_statistic
from cdse_panel.coresponse_attribution.target_omissions import target_omissions


class ProgramAttributionStatistics(unittest.TestCase):
    def test_maximum_test_counts_ties_keeps_draws_aligned_and_handles_constant_scores(self):
        errors = np.array([[0., 0., 5.], [0., 0., 5.], [1., 1., 5.], [1., 1., 5.], [1., 1., 5.]])
        z, count, probability = max_statistic(errors)
        self.assertEqual(z[2], 0.)
        np.testing.assert_array_equal(count, [1, 1, 4])
        np.testing.assert_allclose(probability, [.4, .4, 1.])

        errors[[1, 2], 1] = errors[[2, 1], 1]
        _, count, probability = max_statistic(errors)
        np.testing.assert_array_equal(count, [2, 2, 4])
        np.testing.assert_allclose(probability, [.6, .6, 1.])

    def test_omission_is_from_both_pair_positions_and_contributions_sum_to_pooled_gain(self):
        pairs = pd.DataFrame({"target_a": ["A", "B", "C", "B"], "target_b": ["D", "A", "D", "C"]})
        actual = np.array([[10., 1.], [20., 1.], [2., 4.], [4., 6.]])
        controls = np.array([[4., 3.], [5., 4.], [3., 3.], [5., 8.]])
        losses = np.stack([actual, actual, controls])
        overall, split = target_omissions(losses, pairs, ["first", "second"])
        omit_a = overall.set_index("omitted_target").loc["A"]
        self.assertEqual(omit_a.n_removed, 2)
        self.assertEqual(omit_a.n_remaining, 2)
        self.assertAlmostEqual(omit_a.biological_mae, 4.)
        self.assertAlmostEqual(omit_a.matched_mean_mae, 4.375)
        self.assertEqual(omit_a.n_random_as_good, 1)
        self.assertAlmostEqual(omit_a.p_one_sided, 2 / 3)
        contributions = split.groupby("omitted_target").advantage.mean()
        np.testing.assert_allclose(contributions, overall.set_index("omitted_target").loc[contributions.index, "advantage"])
        self.assertAlmostEqual(split.query("program == 'first' and omitted_target == 'A'").advantage.item(), .5)
