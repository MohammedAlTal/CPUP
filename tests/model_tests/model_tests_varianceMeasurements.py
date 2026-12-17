import unittest

import numpy as np
import pandas as pd

from cdse_panel.variance_measure_draws import variance_measure_draws


class VarianceMeasurements(unittest.TestCase):
    def test_shared_control_draws_and_condition_isolation(self):
        """Keep identical conditions aligned across reference draws and isolate a change in held-out support."""
        cells = pd.DataFrame([
            ("a", -1, 1, "control", 100, 0, 20),
            ("b", -1, 1, "control", 200, 40, 10),
            ("c", -1, 2, "control", 100, 10, 10),
            ("d", 0, 1, "first", 100, 10, 0),
            ("e", 0, 2, "first", 300, 90, 15),
            ("f", 1, 1, "second", 100, 10, 0),
            ("g", 1, 2, "second", 300, 90, 15),
        ], columns=["barcode", "condition_id", "gemgroup", "guide_identity", "library_umis", "m1", "m2"])
        panels = {"program": ["m1", "m2"]}
        point, draws, strata = variance_measure_draws(cells, panels, seed=4518, draws=100)
        self.assertEqual(strata, 6)
        self.assertGreater(draws.std(), 0)
        np.testing.assert_array_equal(draws[:, 0], draws[:, 1])
        treated = np.array([100, 15]) / 400
        control = 0.25 * np.array([40, 30]) / 300 + 0.75 * np.array([10, 10]) / 100
        expected = np.log2((1e6 * treated + 0.05) / (1e6 * control + 0.05)).mean()
        np.testing.assert_allclose(point, expected, atol=1e-13, rtol=0)
        cells.loc[len(cells)] = ["h", 0, 2, "first", 100, 4, 80]
        _, changed, _ = variance_measure_draws(cells, panels, seed=4518, draws=100)
        np.testing.assert_array_equal(draws[:, 1], changed[:, 1])
        self.assertFalse(np.array_equal(draws[:, 0], changed[:, 0]))
