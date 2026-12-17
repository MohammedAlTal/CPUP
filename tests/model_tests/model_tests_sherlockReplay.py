import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from cdse_panel.sherlock_evaluate import sherlock_evaluate


class SherlockReplay(unittest.TestCase):
    def test_frozen_endpoint_and_query_isolation(self):
        """Changing all held-out gene values after filtering must leave local fits unchanged."""
        base = Path(__file__).resolve().parents[1] / "results/sherlock_comparison"
        with np.load(base / "profiles.npz", allow_pickle=False) as bundle:
            profiles = dict(bundle)
        annotations = pd.read_csv(base / "interaction-labels.csv")
        reported = pd.read_csv(base / "reported-runs.csv")
        scores, _, split, forecasts = sherlock_evaluate(profiles, annotations, reported)
        test = split.query("group == 'held_out'")
        self.assertEqual((len(test),test.cells.sum()),(22,6629))
        self.assertAlmostEqual(scores.set_index("method").pooled_pearson.cdse_ridge, .888216287018, places=9)
        held = np.isin(profiles["labels"], test.combination)
        profiles["effects"][held] = np.random.default_rng(45).normal(size=(22,3270))
        altered = sherlock_evaluate(profiles, annotations, reported)[-1]
        for model in forecasts:
            np.testing.assert_array_equal(forecasts[model], altered[model])
