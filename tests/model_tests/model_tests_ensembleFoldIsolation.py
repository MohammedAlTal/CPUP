from pathlib import Path
import unittest

import pandas as pd

from cdse_panel.fit_v1_ensemble import fit_v1_ensemble
from cdse_panel.predict_v1_models import MODEL_IDS


class EnsembleFoldIsolation(unittest.TestCase):
    def test_outer_outcomes_cannot_change_their_weights_or_forecasts(self):
        """Perturb each outer fold's labels and verify its nested weights and predictions are identical."""
        results = Path(__file__).resolve().parents[1] / "results"
        baseline = results / "development_addition"
        dev = pd.read_csv(baseline / "development-addition.csv")
        inputs = (pd.read_csv(results / "pair_split" / "pairs.csv"),
                  pd.read_csv(baseline / "single-score-scales.csv"),
                  pd.read_csv(results / "single_responses" / "half-scores.csv"),
                  pd.read_csv(baseline / "locked-test-addition.csv"))
        original = fit_v1_ensemble(dev, *inputs)
        for fold in range(1, 6):
            with self.subTest(outer_fold=fold):
                changed = dev.copy()
                heldout = changed["development_fold"].eq(fold)
                changed.loc[heldout, "observed_shift"] += 100
                changed.loc[heldout, "residual"] += 100
                changed["absolute_error"] = changed["residual"].abs()
                changed["standardized_absolute_error"] = changed["absolute_error"] / changed["scale"]
                refit = fit_v1_ensemble(changed, *inputs)
                for table in ("weights", "ridge_fits"):
                    fitted = original[table]["outer_fold"].eq(fold)
                    pd.testing.assert_frame_equal(refit[table].loc[fitted], original[table].loc[fitted],
                                                  check_exact=True)
                scored = original["development_predictions"]["development_fold"].eq(fold)
                columns = ["target_a", "target_b", "panel_id", *MODEL_IDS]
                pd.testing.assert_frame_equal(refit["development_predictions"].loc[scored, columns],
                                              original["development_predictions"].loc[scored, columns],
                                              check_exact=True)
