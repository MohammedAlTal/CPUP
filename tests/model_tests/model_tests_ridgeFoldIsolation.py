from pathlib import Path
import unittest

import pandas as pd

from cdse_panel.cross_validate_ridge import cross_validate_ridge


class RidgeFoldIsolation(unittest.TestCase):
    def test_changing_held_out_outcomes_leaves_their_predictions_and_fit_unchanged(self):
        """Change each fold's outcomes and check that its model and forecasts stay identical."""
        results = Path(__file__).resolve().parents[1] / "results"
        addition = results / "development_addition"
        rows = pd.read_csv(addition / "development-addition.csv")
        pairs = pd.read_csv(results / "pair_split" / "pairs.csv")
        scales = pd.read_csv(addition / "single-score-scales.csv")
        original, fits = cross_validate_ridge(rows, pairs, scales)
        self.assertEqual(len(original), 416)
        self.assertEqual(len(fits), 20)
        self.assertFalse(original.duplicated(["target_a", "target_b", "panel_id"]).any())
        for fold in range(1, 6):
            with self.subTest(fold=fold):
                changed = rows.copy()
                held_out = changed["development_fold"].eq(fold)
                changed.loc[held_out, "observed_shift"] += 100
                changed.loc[held_out, "residual"] += 100
                changed["absolute_error"] = changed["residual"].abs()
                changed["standardized_absolute_error"] = changed["absolute_error"] / changed["scale"]
                predictions, new_fits = cross_validate_ridge(changed, pairs, scales)
                rows_in_fold = original["development_fold"].eq(fold)
                self.assertTrue((predictions.loc[rows_in_fold, "observed_shift"]
                                 > original.loc[rows_in_fold, "observed_shift"] + 99).all())
                pd.testing.assert_series_equal(predictions.loc[rows_in_fold, "ridge_score"],
                                               original.loc[rows_in_fold, "ridge_score"], check_exact=True)
                fit_in_fold = fits["development_fold"].eq(fold)
                pd.testing.assert_frame_equal(new_fits.loc[fit_in_fold], fits.loc[fit_in_fold], check_exact=True)
