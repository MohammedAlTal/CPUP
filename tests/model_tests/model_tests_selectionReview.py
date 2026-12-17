import unittest

import numpy as np
import pandas as pd

from cdse_panel.selection_review.selection_tables import selection_tables


class SelectionReviewTest(unittest.TestCase):
    def test_contexts_are_averaged_before_pair_bootstrap_and_incident_pair_deletion(self):
        cases = pd.DataFrame({"target_a": ["A", "A", "A", "A", "B", "B"],
                              "target_b": ["B", "B", "C", "C", "D", "D"],
                              "held_target": ["A", "B", "A", "C", "B", "D"],
                              "development_fold": [1, 1, 2, 2, 3, 3]})
        center = np.ones((2, 6, 2))
        # Context differences after averaging the two randomizations are [0, 2, 0, 8, 6, 0].
        deltas = np.array([0, 2, 0, 8, 6, 0])[None, :, None]
        variance = center + deltas * np.array([0, 2])[:, None, None]
        tables = selection_tables(cases, ["x", "y"], [1, 2], center, variance)
        overall = tables["overall"].set_index("weighting")
        np.testing.assert_array_equal(tables["pair-scores"].variance_minus_center, [1, 4, 3])
        self.assertAlmostEqual(overall.loc["pair", "variance_minus_center"], 8 / 3)
        self.assertEqual(overall.loc["target", "variance_minus_center"], 3)
        self.assertEqual(overall.loc["pair", "draws_tied"], 1)
        # Per-target differences are A = 0, B = 4, C = 8, D = 0.
        np.testing.assert_array_equal(tables["target-scores"].variance_minus_center, [0, 4, 8, 0])
        deleted = tables["target-deletions"].set_index("removed_target").loc["A"]
        self.assertEqual(deleted.n_removed_pairs, 2)
        self.assertEqual(deleted.variance_minus_center, 3)
        boot = np.random.default_rng(4480).choice([1, 4, 3], (4000, 3)).mean(axis=1)
        np.testing.assert_allclose(overall.loc["pair", ["pair_bootstrap_low", "pair_bootstrap_high"]],
                                   np.quantile(boot, [.025, .975]))
        self.assertTrue(pd.isna(overall.loc["target", "pair_bootstrap_low"]))
