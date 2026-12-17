import unittest

import numpy as np
import pandas as pd

from cdse_panel.program_nonlinear.choose_inner_depth import choose_inner_depth
from cdse_panel.program_nonlinear.nested_predictions import nested_predictions


class NestedProgramTree(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(113)
        n = 75
        self.rows = pd.DataFrame({
            "program_id": ["rna1"] * n + ["rna2"] * n, "role": ["primary"] * n + ["sensitivity"] * n,
            "pair_id": np.tile(np.arange(n), 2), "development_fold": np.tile(np.arange(n) % 5 + 1, 2),
            "parent_a": rng.normal(size=2*n), "parent_b": rng.normal(size=2*n), "observed": rng.normal(size=2*n),
        })

    def test_outer_outcomes_cannot_change_their_own_fits_or_depth(self):
        original = nested_predictions(self.rows)
        changed = self.rows.copy()
        changed.loc[changed.development_fold.eq(2), "observed"] += 200
        new = nested_predictions(changed)
        for name, fields in [("oof-predictions.csv", ["pair_id", "program_id", "calibrated", "nonlinear", "selected_depth"]),
                             ("inner-scores.csv", list(original["inner-scores.csv"].columns)),
                             ("outer-tree-nodes.csv", list(original["outer-tree-nodes.csv"].columns))]:
            selector = "development_fold" if name == "oof-predictions.csv" else "outer_fold"
            a = original[name].loc[original[name][selector].eq(2), fields]
            b = new[name].loc[new[name][selector].eq(2), fields]
            pd.testing.assert_frame_equal(a.reset_index(drop=True), b.reset_index(drop=True))
        nodes = original["outer-tree-nodes.csv"].query("left == -1")
        self.assertTrue(nodes.training_pairs.ge(12).all())

    def test_depth_ties_and_sensitivity_isolation(self):
        rows = self.rows.query("development_fold != 5").copy()
        rows["sum"] = rows.parent_a + rows.parent_b
        rows["absolute_difference"] = (rows.parent_a - rows.parent_b).abs()
        rows["observed"] = rows["sum"]
        shallow, _, _ = choose_inner_depth(rows)
        self.assertEqual(shallow, 1)
        rows.loc[rows.role.eq("sensitivity"), "observed"] += 998
        unchanged, scores, summary = choose_inner_depth(rows)
        self.assertEqual(unchanged, 1)
        self.assertEqual(len(scores), 8)
        self.assertEqual(summary, {"depth_1_mae": 0., "depth_2_mae": 0.})


if __name__ == "__main__":
    unittest.main()
