import unittest

import numpy as np

from cdse_panel.random_family_review.family_contrast import family_contrast
from cdse_panel.random_family_review.holm_probabilities import holm_probabilities


class MatchedFamilyReview(unittest.TestCase):
    def test_randomization_counts_equal_controls_and_pairs_stay_paired(self):
        scores = np.array([[1., 3.], [3., 3.], [2., 2.], [2., 4.]])
        resamples = np.array([[1., 0.], [0., 1.], [.5, .5]])
        contrast = family_contrast(scores, resamples)
        self.assertEqual(contrast["n_random_as_good"], 1)
        self.assertEqual(contrast["p_one_sided"], .5)
        self.assertAlmostEqual(contrast["advantage"], 2 / 3)
        self.assertEqual(contrast["n_pairs_better"], 1)
        self.assertLess(contrast["pair_ci_low"], .1)
        self.assertGreater(contrast["pair_ci_high"], 1.2)

    def test_holm_preserves_order_and_ties(self):
        p = [.032, .002, .8, .01, .032]
        np.testing.assert_allclose(holm_probabilities(p), [.096, .01, .8, .04, .096])
