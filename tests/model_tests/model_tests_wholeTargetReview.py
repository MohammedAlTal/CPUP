import unittest

import numpy as np
import pandas as pd

from cdse_panel.target_holdout_review.holdout_tables import holdout_tables
from cdse_panel.target_holdout_review.matched_score import matched_score


class WholeTargetReview(unittest.TestCase):
    def test_pair_and_target_weights_and_two_sided_case_deletion(self):
        # Each row tests a different held endpoint of its pair.
        pairs = [("A", "B"), ("A", "C"), ("B", "D")]
        cases = pd.DataFrame([(a, b, held) for a, b in pairs for held in (a,b)],
                             columns=["target_a", "target_b", "held_target"])
        biological = np.array([1., 3., 10., 4., 5., 7.])[:, None]
        losses = np.stack([biological, np.full_like(biological, 6.), np.full_like(biological, 8.)])
        result = holdout_tables(losses, cases, ["p"], biological, biological)
        summary = result["overall"].set_index("weighting")
        self.assertAlmostEqual(summary.loc["pair", "biological_mae"], (2+7+6)/3)
        self.assertAlmostEqual(summary.loc["target", "biological_mae"], (5.5+4+4+7)/4)
        deleted = result["target-deletions"].set_index("removed_target")
        self.assertEqual(deleted.loc["A", "n_scored_pairs"], 1)
        self.assertAlmostEqual(deleted.loc["A", "biological_mae"], 6.)
        self.assertAlmostEqual(summary.loc["pair", "p_one_sided"], 1/3)
        repeated = cases.copy()
        repeated.loc[1, "held_target"] = "A"
        with self.assertRaises(ValueError):
            holdout_tables(losses, repeated, ["p"], biological, biological)

    def test_tied_random_score_counts_as_good(self):
        result = matched_score(np.array([5., 4., 5., 6.]))
        self.assertEqual(result["n_random_as_good"], 2)
        self.assertEqual(result["p_one_sided"], .75)
