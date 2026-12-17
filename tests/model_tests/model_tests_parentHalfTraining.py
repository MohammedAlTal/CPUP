from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from cdse_panel.ensemble_half_features import ensemble_half_features
from cdse_panel.ensemble_parent_features import ensemble_parent_features
from cdse_panel.fit_parent_half_training import fit_parent_half_training
from cdse_panel.fit_ridge_fold import fit_ridge_fold
from cdse_panel.parent_training_errors import MODELS
from cdse_panel.ridge_development_rows import ridge_development_rows


class ParentHalfTraining(unittest.TestCase):
    def test_heldout_labels_are_isolated_and_half_labels_are_exchangeable(self):
        """Change one fold's outcomes, exchange the halves and independently replay both training targets."""
        root = Path(__file__).resolve().parents[1] / "results"
        rows = ridge_development_rows(pd.read_csv(root / "development_addition/development-addition.csv"),
                                      pd.read_csv(root / "pair_split/pairs.csv"),
                                      pd.read_csv(root / "development_addition/single-score-scales.csv"))
        halves = pd.read_csv(root / "single_responses/half-scores.csv")
        base = fit_parent_half_training(rows, halves)
        pred = base["predictions"]
        keys = ["target_a", "target_b", "panel_id", "development_fold"]
        self.assertEqual(len(pred.drop_duplicates(keys)), 416)
        self.assertEqual(len(pred), 416)
        cases = base["parent-holdouts"].drop_duplicates(["target_a", "target_b", "holdout"])
        self.assertEqual((len(cases), cases.holdout.nunique(), cases.partner_absent.sum()), (208, 70, 23))
        self.assertTrue((cases.holdout.eq(cases.target_a) | cases.holdout.eq(cases.target_b)).all())
        original = pd.read_csv(root / "development_ridge/oof-predictions.csv")
        check = pred.merge(original, on=keys, validate="one_to_one")
        np.testing.assert_allclose(check.ridge, check.ridge_score, atol=1e-12, rtol=0)

        swapped = halves.rename(columns={"score_a": "score_b", "score_b": "score_a"})
        alternate = fit_parent_half_training(rows, swapped, include_parent_holdouts=False)
        np.testing.assert_allclose(pred[list(MODELS)], alternate["predictions"][list(MODELS)], atol=1e-12, rtol=0)
        changed = rows.copy()
        changed.loc[changed.development_fold.eq(2), "observed_shift"] += 10
        altered = fit_parent_half_training(changed, halves, include_parent_holdouts=False)
        held = pred.development_fold.eq(2)
        np.testing.assert_allclose(pred.loc[held, list(MODELS)], altered["predictions"].loc[held, list(MODELS)],
                                   atol=1e-12, rtol=0)
        for panel, group in rows.groupby("panel_id"):
            scale = group.scale.iloc[0]
            a, b = ensemble_half_features(group, halves.loc[halves.panel_id.eq(panel)], scale)
            x = np.concatenate([a, b], axis=1)
            full = ensemble_parent_features(group.single_a_score.to_numpy() / scale,
                                            group.single_b_score.to_numpy() / scale)
            forecasts = pred.loc[pred.panel_id.eq(panel)].set_index(keys).reindex(pd.MultiIndex.from_frame(group[keys]))
            for fold in range(1, 6):
                test = group.development_fold.eq(fold).to_numpy()
                for name, sums in (("same", x[:, :, 0]), ("opposite", np.roll(x[:, :, 0], 10, axis=1))):
                    residual = group.observed_shift.to_numpy()[:, None] / scale - sums
                    correction, _ = fit_ridge_fold(x[~test].reshape(-1, 3), residual[~test].ravel(), full[test])
                    expected = group.additive_score.to_numpy()[test] + scale * correction
                    np.testing.assert_allclose(forecasts.loc[test, name], expected, atol=1e-12, rtol=0)
