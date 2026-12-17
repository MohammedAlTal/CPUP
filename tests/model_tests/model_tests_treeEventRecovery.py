import unittest

import numpy as np
import pandas as pd

from cdse_panel.program_nonlinear.label_large_events import label_large_events
from cdse_panel.program_nonlinear.signed_event_metrics import signed_event_metrics


class TreeEventRecovery(unittest.TestCase):
    def test_cutoff_excludes_held_outcome_and_requires_strict_signed_exceedance(self):
        """A tied residual is ordinary and a prediction on the wrong side gives a false call and a miss."""
        forecasts = pd.DataFrame({"program_id": "p", "role": "primary", "target_a": "A", "target_b": ["B", "C", "D", "E"],
                                  "pair_id": ["A+B", "A+C", "A+D", "A+E"], "development_fold": [1, 2, 3, 4],
                                  "observed": [12., 12., 12., 5.], "addition": 10.,
                                  "calibrated": [10., 10., 10., 8.], "nonlinear": [10., 10., 10., 15.]})
        thresholds = pd.DataFrame({"program_id": "p", "held_fold": [1, 2, 3, 4],
                                   "n_training_pairs": 3, "large_departure_cutoff": [4.4, 4.4, 4.4, 2.]})
        labels = label_large_events(forecasts, thresholds)
        self.assertEqual(labels.observed_direction.tolist(), ["ordinary", "ordinary", "ordinary", "below"])
        self.assertTrue(labels.calibrated_direction.eq("ordinary").all())
        events, _ = signed_event_metrics(labels)
        indexed = events.set_index(["model", "direction"])
        self.assertTrue(np.isnan(indexed.loc[("calibrated", "below"), "precision"]))
        self.assertEqual(indexed.loc[("nonlinear", "above"), "false_positives"], 1)
        self.assertEqual(indexed.loc[("nonlinear", "below"), "false_negatives"], 1)
        self.assertEqual(indexed.true_positives.sum(), 0)


if __name__ == "__main__":
    unittest.main()
