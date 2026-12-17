import unittest

import numpy as np
import pandas as pd

from cdse_panel.program_errors.direction_summaries import direction_summaries
from cdse_panel.program_errors.label_program_errors import label_program_errors
from cdse_panel.program_errors.pair_strata import pair_strata


class ProgramErrorDirections(unittest.TestCase):
    def test_signed_definitions_with_negative_and_zero_predictions(self):
        data = pd.DataFrame({
            "role": "primary", "pair_id": "a+b", "program_id": list("abcd"), "scale": .4,
            "parent_a": [-1., 1., 0., -.001], "parent_b": [-1., -1., 2., 1.],
            "observed": [-1., -1., 2.+1.e-14, 0.], "calibrated": [-1.5, -.25, 2., .5],
        })
        data["addition"] = data.parent_a + data.parent_b
        out = label_program_errors(data)
        self.assertEqual(list(out.parent_direction), ["same", "opposite", "zero", "opposite"])
        self.assertEqual(list(out.double_direction), ["above", "below", "tied", "below"])
        np.testing.assert_allclose(out.signed_miss.iloc[:2], [.5, -.75])
        np.testing.assert_allclose(out.signed_miss_log2.iloc[:2], [.20, -.30])

    def test_standardized_errors_get_equal_pair_weight_inside_each_stratum(self):
        # Sparse cells deliberately give one pair three times as many endpoints as the other.
        roles = pd.DataFrame({
            "role": "primary", "target_a": ["A"]*3 + ["C"], "target_b": ["B"]*3 + ["D"],
            "development_fold": [1]*3 + [2], "pair_id": ["A+B"]*3 + ["C+D"],
            "program_id": ["a", "b", "c", "a"], "scale": 1., "parent_a": 1., "parent_b": -1.,
            "observed": [2., 2., 2., 0.5], "calibrated": [0., 0., 0., .5], "addition": 0.,
        })
        detail = label_program_errors(roles)
        grouped = pair_strata(detail)
        summary, _, _ = direction_summaries(grouped, seed=4480, draws=100)
        one = summary.query("parent_direction == 'opposite' and double_direction == 'above'").iloc[0]
        self.assertEqual(one.calibrated_mae, 1.)
        self.assertEqual(one.addition_mae, 1.25)
        self.assertEqual(one.calibration_gain, .25)
        self.assertEqual((one.n_pair_programs, one.n_pairs), (4, 2))
        self.assertLess(one.calibrated_mae_low, one.calibrated_mae)
        self.assertGreater(one.calibrated_mae_high, one.calibrated_mae)
        with self.assertRaisesRegex(ValueError, "occur once"):
            pair_strata(pd.concat([detail, detail.iloc[:1]]))


if __name__ == "__main__":
    unittest.main()
