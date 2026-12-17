import unittest
from itertools import combinations

import numpy as np
import pandas as pd

from cdse_panel.cross_panel_models.forecast_orientation import forecast_orientation


class CrossPanelFoldIsolation(unittest.TestCase):
    def test_measured_and_shuffled_forecasts_ignore_hidden_outcomes_in_their_own_fold(self):
        rng = np.random.default_rng(4480)
        targets = np.array(list("ABCDEFGHIJKL"))
        pairs = list(combinations(targets, 2))[:35]
        n = len(pairs)
        centers = ["glycolytic_enzymes", "g1s_replication"]
        programs = np.array([*centers, *(f"hidden{i}" for i in range(30))])
        folds = np.arange(n) % 5 + 1
        data = {"programs": programs, "centers": centers, "targets": targets,
                "target_a": np.array([a for a, b in pairs]), "target_b": np.array([b for a, b in pairs]),
                "pair_ids": np.array(["+".join(pair) for pair in pairs]), "folds": folds,
                "full_single": rng.normal(size=(len(targets), len(programs))),
                "half_single": rng.normal(size=(10, 2, len(targets), len(programs)))}
        observed_center = rng.normal(size=(n, len(centers)))
        original = rng.normal(size=(n, len(programs)))
        perturbed = original.copy()
        perturbed[folds == 3, 2:] += 1000
        sizes = np.repeat(40, n)
        forecasts = []
        for truth in [original, perturbed]:
            predictions, _, mapping = forecast_orientation(
                data, "norman", "mixed", 4480, np.arange(n), "A", "B", observed_center, truth,
                sizes, sizes, centers, None)
            held = predictions.loc[predictions.development_fold.eq(3)]
            forecasts.append(held.filter(regex="^(ridge_|ensemble_)"))
            donors = mapping.set_index("pair_id").development_fold
            np.testing.assert_array_equal(mapping.development_fold, donors.loc[mapping.shuffled_source_pair_id])
            self.assertFalse(mapping.pair_id.eq(mapping.shuffled_source_pair_id).any())
        pd.testing.assert_frame_equal(*forecasts, check_exact=True)
