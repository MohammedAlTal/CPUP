import unittest

import numpy as np
import pandas as pd

from cdse_panel.addition_scales.program_scale_forecasts import program_scale_forecasts
from cdse_panel.program_ablation.matched_cpm import matched_cpm


class ScaleForecasts(unittest.TestCase):
    def test_gene_level_nulls_and_floor_before_program_mean(self):
        # One gene increases while the other gene's linear extrapolation crosses zero.
        archive = {
            "stable_gene_ids": ["g1", "g2"], "single_conditions": ["A", "B"], "double_conditions": ["A+B"],
            "single_cpm": np.array([[10., 0.], [4., 1.]]), "single_ref_cpm": np.array([[5., 8.], [2., 6.]]),
            "double_cpm": np.array([[20., 2.]]), "double_ref_cpm": np.array([[6., 4.]]),
        }
        pairs = pd.DataFrame({"pair_id": ["A+B"], "target_a": ["A"], "target_b": ["B"]})
        markers = pd.DataFrame({"program_id": ["p", "p"], "stable_gene_id": ["g1", "g2"], "weight": [.5, .5]})
        endpoints = pd.DataFrame({"program_id": ["p"], "endpoint_label": ["p"], "role": ["primary"], "marker_count": [2]})
        result, boundary = program_scale_forecasts(archive, pairs, markers, endpoints)
        row = result.iloc[0]
        self.assertEqual(boundary.stable_gene_id.tolist(), ["g2"])
        self.assertEqual(row.negative_linear_markers, 1)
        self.assertEqual(row.unbounded_linear_null_cpm, (7-13)/2)
        self.assertEqual(row.linear_null_cpm, (7-4)/2)
        self.assertAlmostEqual(row.linear_null_log, np.log2([13.05/6.05, .05/4.05]).mean())
        original = np.log2((archive["single_cpm"]+.05)/(archive["single_ref_cpm"]+.05)).sum(axis=0)
        self.assertAlmostEqual(row.unbounded_log_null_log, original.mean())
        expected_log_null = np.maximum(0, (archive["double_ref_cpm"]+.05)*2**original-.05)
        self.assertAlmostEqual(row.log_null_log, np.log2((expected_log_null+.05)/(archive["double_ref_cpm"]+.05)).mean())
        swapped = pairs.assign(target_a=pairs.target_b, target_b=pairs.target_a)
        reverse, _ = program_scale_forecasts(archive, swapped, markers, endpoints)
        cols = ["linear_null_log", "log_null_log", "linear_null_cpm", "log_null_cpm"]
        np.testing.assert_allclose(result[cols], reverse[cols])

    def test_condition_reference_uses_its_library_by_lane(self):
        lanes = pd.DataFrame([["S", "", 1, 100, 1], ["S", "", 2, 50, 2],
                              ["single", "A", 1, 50, 2], ["single", "A", 2, 150, 3]],
                             columns=["condition_role", "condition", "gemgroup", "library_umis", "gene"])
        observed, control = matched_cpm(lanes, ["gene"], "single", "S")
        self.assertEqual(observed.loc["A", "gene"], 25000.)
        self.assertEqual(control.loc["A", "gene"], 32500.)


if __name__ == "__main__":
    unittest.main()
