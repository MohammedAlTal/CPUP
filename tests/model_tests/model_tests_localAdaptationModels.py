import unittest

import numpy as np
import pandas as pd

from cdse_panel.local_adaptation.assay_curve import assay_curve
from cdse_panel.local_adaptation.budget_predictions import budget_predictions
from cdse_panel.local_adaptation.calibration_orders import calibration_orders


class LocalAdaptationModels(unittest.TestCase):
    def test_matched_fits_match_scalar_augmented_least_squares(self):
        rng = np.random.default_rng(33)
        x = rng.normal(size=(2, 30, 4, 11))
        x[..., 2] = 1.0
        anchors = rng.normal(size=(2, 30, 4, 2))
        y = rng.normal(size=(2, 30, 4))
        held = np.arange(23, 30)
        for k in (0, 1, 4, 22):
            support = np.arange(k)
            pred = budget_predictions(x, y[:, support], anchors, support, held)
            if k == 0:
                np.testing.assert_array_equal(pred, anchors[:, held])
                continue
            for side in range(2):
                for p in range(4):
                    design = np.column_stack((np.ones(k), x[side, support, p]))
                    ridge_rows = np.column_stack((np.zeros(11), np.eye(11) * np.sqrt(k * 0.1)))
                    expected_x = np.column_stack((np.ones(len(held)), x[side, held, p]))
                    for anchor in range(2):
                        residual = y[side, support, p] - anchors[side, support, p, anchor]
                        beta = np.linalg.lstsq(np.vstack([design, ridge_rows]),
                                               np.r_[residual, np.zeros(11)], rcond=None)[0]
                        expected = anchors[side, held, p, anchor] + expected_x @ beta
                        np.testing.assert_allclose(pred[side, :, p, anchor], expected, atol=1e-11)

    def test_other_held_labels_cannot_change_an_untouched_pairs_forecast_error(self):
        rng = np.random.default_rng(930)
        n = 90
        ids = np.array([f"pair-{i}" for i in range(n)])
        folds = np.tile(np.arange(1, 6), n // 5)
        orders = calibration_orders("norman", ids, folds)
        orders = orders.loc[orders.draw.eq(0)]
        x = rng.normal(size=(2, n, 3, 11))
        y = rng.normal(size=(2, n, 3))
        anchors = rng.normal(size=(2, n, 3, 2))
        local = rng.normal(size=(2, n, 3))
        clean = assay_curve(x, y, anchors, local, ids, folds, orders)
        corrupted = y.copy()
        corrupted[:, (folds == 1) & (ids != ids[0])] += 1e4
        changed = assay_curve(x, corrupted, anchors, local, ids, folds, orders)
        pd.testing.assert_frame_equal(clean.loc[clean.pair_id.eq(ids[0])], changed.loc[changed.pair_id.eq(ids[0])])
        zero = clean.loc[clean.budget.eq("0")]
        np.testing.assert_allclose(zero.adapted, zero.frozen_source, atol=1e-14)
        np.testing.assert_allclose(zero.local, zero.addition, atol=1e-14)

    def test_nested_sampling_register_does_not_depend_on_input_order(self):
        ids = np.array([f"pair-{i}" for i in range(115)])
        folds = np.tile(np.arange(1, 6), 23)
        orders = calibration_orders("wessels", ids, folds)
        shuffled = np.random.default_rng(31).permutation(len(ids))
        repeated = calibration_orders("wessels", ids[shuffled], folds[shuffled])
        pd.testing.assert_frame_equal(orders, repeated)
        for (fold, draw), pairs in orders.groupby(["outer_fold", "draw"]):
            self.assertEqual(set(pairs.pair_id), set(ids[folds != fold]))
            self.assertEqual(pairs.position.tolist(), list(range(1, 93)))
            generator = np.random.default_rng(np.random.SeedSequence([4480, 1, fold, draw]))
            np.testing.assert_array_equal(pairs.pair_id, generator.permutation(np.sort(ids[folds != fold])))
