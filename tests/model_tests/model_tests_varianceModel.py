from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from cdse_panel.variance_inputs import variance_inputs
from cdse_panel.variance_losses import variance_losses


@unittest.skipUnless(find_spec("scipy"), "The nonnegative depth regression requires SciPy.")
class VarianceModel(unittest.TestCase):
    def test_realized_depth_outcomes_and_resamples_are_isolated(self):
        """Perturb each held-out fold and verify every mean, dispersion component and training weight."""
        from cdse_panel.variance_predictions import variance_predictions

        arrays, archived, _ = variance_inputs(Path(__file__).resolve().parents[1] / "results")
        baseline = variance_predictions(arrays, archived)
        predictions = baseline["predictions"]
        keys = ["target_a", "target_b", "panel_id", "development_fold"]
        check = predictions.merge(archived[[*keys, "ridge"]], on=keys, validate="one_to_one")
        self.assertEqual(len(check), 104 * 4)
        np.testing.assert_allclose(check.fixed * check.scale, check.ridge, atol=1e-12, rtol=0)
        np.testing.assert_allclose(check.variable_variance,
                                   check.parent_variance + check.planned_double_variance + check.remaining_variance)
        for fold in range(1, 6):
            altered = {key: value.copy() for key, value in arrays.items()}
            mask = arrays["folds"] == fold
            altered["doubles"][mask] += 2
            altered["double_draws"][:, mask] *= 20
            altered["double_n"][mask] = 9999
            variants = variance_predictions(altered, archived)
            held = predictions.development_fold.eq(fold)
            columns = ["fixed", "variable", "fixed_variance", "variable_variance", "remaining_variance",
                       "parent_variance", "planned_double_variance"]
            pd.testing.assert_frame_equal(predictions.loc[held, columns], variants["predictions"].loc[held, columns],
                                          check_exact=True)
            train = baseline["training-weights"].outer_fold.eq(fold)
            pd.testing.assert_frame_equal(baseline["training-weights"].loc[train],
                                          variants["training-weights"].loc[train], check_exact=True)

    def test_distribution_scores_in_native_and_standardized_units(self):
        """Check the interval miss penalty, Gaussian log score and change of scale on known observations."""
        frame = pd.DataFrame({"target_a": ["A", "C"], "target_b": ["B", "D"], "panel_id": "test",
                              "development_fold": 1, "n_cells": 100, "scale": 2.0,
                              "observed": [0.0, 2.0], "fixed": 0.0, "fixed_variance": 1.0})
        scores = variance_losses(frame, "fixed")
        radius = 1.6448536269514722
        np.testing.assert_allclose(scores.upper_90_log2, 2 * radius)
        np.testing.assert_array_equal(scores.coverage_90, [1, 0])
        np.testing.assert_allclose(scores.interval_score_90, [2 * radius, 2 * radius + 20 * (2 - radius)])
        np.testing.assert_allclose(scores.nll, 0.5 * np.log(2 * np.pi) + np.array([0, 2]))
