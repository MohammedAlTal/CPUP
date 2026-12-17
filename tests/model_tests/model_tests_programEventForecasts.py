import itertools
import unittest

import numpy as np
import pandas as pd

from cdse_panel.program_events.fit_event_fold import MODELS, fit_event_fold
from cdse_panel.program_events.summarize_event_calls import summarize_event_calls


class TestProgramEventForecasts(unittest.TestCase):
    def test_thresholds_are_training_only_and_parent_order_is_exchangeable(self):
        rng = np.random.default_rng(837)
        singles = rng.normal(size=(9, 4))
        pairs = np.array(list(itertools.combinations(range(9), 2)))
        history, query = pairs[:30], pairs[30:]
        residual = rng.normal(size=(len(history), 4)) * [.1, 1., .5, .2]
        measured = singles[history].sum(axis=1) + residual
        cutoff, scores, signs, _ = fit_event_fold(singles, history, measured, query)
        np.testing.assert_allclose(cutoff, np.quantile(abs(residual), .9, axis=0))
        _, swapped_scores, swapped_signs, _ = fit_event_fold(singles, history[:, ::-1], measured, query[:, ::-1])
        for method in MODELS:
            np.testing.assert_allclose(scores[method], swapped_scores[method], atol=1e-12)
            np.testing.assert_array_equal(signs[method], swapped_signs[method])
        with self.assertRaisesRegex(ValueError, "own history"):
            fit_event_fold(singles, history, measured, history[:1])

    def test_signed_recall_uses_all_measured_events_of_that_sign(self):
        frame = pd.DataFrame({"pair_id": ["one", "one", "two", "two", "three"],
                              "event_direction": [1, -1, 0, -1, 0], "ridge_call": [1, 1, 1, 0, 0],
                              "ridge_sign": [1, 1, -1, 0, 1], "ridge_score": [.9, .8, .6, .2, .1]})
        frame["ridge_call"] = frame.ridge_call.astype(bool)
        row = summarize_event_calls(frame, "ridge", within_pair=True)
        self.assertAlmostEqual(row["prevalence"], .6)
        self.assertAlmostEqual(row["precision"], 2 / 3)
        self.assertAlmostEqual(row["recall"], 2 / 3)
        self.assertEqual(row["above_signed_recall"], 1)
        self.assertEqual(row["below_signed_recall"], 0)
        self.assertEqual(row["event_positive_pairs"], 2)
