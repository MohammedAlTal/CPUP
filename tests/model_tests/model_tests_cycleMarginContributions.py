import unittest

import numpy as np

from cdse_panel.cycle_adaptation_review.margin_contributions import margin_contributions


class MarginContributions(unittest.TestCase):
    def test_countervarying_program_reduces_group_uncertainty(self):
        # With margins (2x, -x), the equally weighted group has margin x/2.
        x = np.array([1.0, 3.0, 6.0, 8.0])
        margins = np.column_stack((2 * x, -x))[:, :, None]
        weights = np.eye(len(x))
        contributions, shares, se = margin_contributions(margins, weights)
        np.testing.assert_allclose(shares[:, 0], [200.0, -100.0])
        np.testing.assert_allclose(contributions.sum(axis=0), [x.mean() / 2])
        np.testing.assert_allclose(se, [x.std(ddof=1) / 2])

    def test_no_variance_has_no_percentage_allocation(self):
        margins = np.zeros((4, 7, 2))
        means, shares, se = margin_contributions(margins, np.eye(4))
        self.assertTrue(np.isnan(shares).all())
        self.assertTrue((means == 0).all() and (se == 0).all())
