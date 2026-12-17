from pathlib import Path
import unittest

import pandas as pd

from cdse_panel.select_pca_cells import select_pca_cells


class TestPCACellSelection(unittest.TestCase):
    def test_sampling_is_stratified_disjoint_and_order_invariant(self):
        """Shuffle eligible cells and verify that the same barcodes, controls and whole-target folds recur."""
        path = (Path(__file__).resolve().parents[1] / "data/program-panels/k562-review-v1"
                / "single-and-control-counts.csv.gz")
        fields = ["barcode", "gemgroup", "construct", "single_target", "condition_role", "library_umis"]
        eligible = pd.read_csv(path, usecols=fields, keep_default_na=False)
        cells = select_pca_cells(eligible)
        pd.testing.assert_frame_equal(cells, select_pca_cells(eligible.sample(frac=1, random_state=37)))
        singles = cells.loc[cells.role.eq("single")]
        self.assertTrue(cells.barcode.is_unique)
        self.assertEqual(len(singles), 6720)
        self.assertTrue(singles.groupby("target").fold.nunique().eq(1).all())
        self.assertTrue(singles.groupby("fold").target.nunique().eq(21).all())
        self.assertTrue(singles.groupby("target").gemgroup.nunique().eq(8).all())
        self.assertTrue(singles.groupby(["target", "half"]).size().eq(32).all())
        controls = cells.loc[cells.role.ne("single")]
        allowed = set(eligible.loc[eligible.condition_role.eq("S_control"), "barcode"])
        self.assertTrue(set(controls.barcode) <= allowed)
        self.assertEqual(controls.role.value_counts().to_dict(), {"fit_control": 500, "reference_control": 500})
        sizes = controls.groupby(["gemgroup", "construct", "role"]).size().unstack()
        self.assertLessEqual((sizes.fit_control - sizes.reference_control).abs().max(), 1)
