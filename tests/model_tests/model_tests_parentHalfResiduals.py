from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from cdse_panel.audit_parent_half_residuals import audit_parent_half_residuals


class ParentHalfResiduals(unittest.TestCase):
    def test_both_residual_definitions_share_a_heldout_correction(self):
        """Swap half labels and alter held-out doubles to check score alignment and fold isolation."""
        results = Path(__file__).resolve().parents[1] / "results"
        labels = pd.read_csv(results / "development_addition/development-labels.csv")
        scales = pd.read_csv(results / "development_addition/single-score-scales.csv")
        halves = pd.read_csv(results / "single_responses/half-scores.csv")
        predictions = audit_parent_half_residuals(labels, scales, halves)["predictions"]
        keys = ["target_a", "target_b", "development_fold", "panel_id", "seed"]
        a = predictions.loc[predictions.feature_half.eq("A")].set_index(keys, verify_integrity=True).sort_index()
        b = predictions.loc[predictions.feature_half.eq("B")].set_index(keys, verify_integrity=True).sort_index()
        self.assertEqual(len(a), 104 * 4 * 10)
        pd.testing.assert_index_equal(a.index, b.index)
        np.testing.assert_allclose(a.same_residual_log2, b.opposite_residual_log2, atol=1e-13)
        np.testing.assert_allclose(a.opposite_residual_log2, a.observed_double_log2 - b.same_parent_sum_log2)
        changed = labels.copy()
        changed.loc[changed.development_fold.eq(2), "observed_shift"] += 10
        altered = audit_parent_half_residuals(changed, scales, halves)["predictions"]
        held = predictions.development_fold.eq(2)
        np.testing.assert_allclose(predictions.loc[held, "heldout_correction_log2"],
                                   altered.loc[held, "heldout_correction_log2"], atol=1e-13)
