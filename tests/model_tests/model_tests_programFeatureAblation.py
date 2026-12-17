import unittest
from tempfile import TemporaryDirectory
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from cdse_panel.program_ablation.ablation_folds import ablation_folds
from cdse_panel.program_ablation.selected_lane_counts import selected_lane_counts


class ProgramFeatureAblation(unittest.TestCase):
    def test_held_outcomes_and_parent_order(self):
        rng = np.random.default_rng(635)
        measurements = pd.DataFrame({"program_id": "example", "pair_id": [f"p{i}" for i in range(35)],
                                     "development_fold": np.tile(np.arange(1, 6), 7), "scale": 1.,
                                     "parent_a": rng.normal(size=35), "parent_b": rng.normal(size=35),
                                     "observed": rng.normal(size=35)})
        original, fits = ablation_folds(measurements)
        swapped = measurements.assign(parent_a=measurements.parent_b, parent_b=measurements.parent_a)
        reversed_predictions, _ = ablation_folds(swapped)
        np.testing.assert_allclose(reversed_predictions.predicted, original.predicted)
        for fold in range(1, 6):
            changed = measurements.copy()
            changed.loc[changed.development_fold.eq(fold), "observed"] += 1000
            new, newfits = ablation_folds(changed)
            held = original.development_fold.eq(fold)
            np.testing.assert_array_equal(original.loc[held, "predicted"], new.loc[held, "predicted"])
            pd.testing.assert_frame_equal(fits.loc[fits.held_fold.eq(fold)], newfits.loc[newfits.held_fold.eq(fold)])
        self.assertEqual(len(fits), 20)
        self.assertFalse(original.duplicated(["program_id", "pair_id", "model"]).any())

    def test_only_allowed_csr_row_spans_are_read(self):
        # The intervening unselected barcode has invalid RNA and must never be indexed.
        with TemporaryDirectory() as tmp, h5py.File(Path(tmp) / "synthetic.h5ad", "w") as handle:
            handle.create_dataset("obs", data=np.array(
                                  [(s.encode(),) for s in ["s", "skip", "a", "d", "b"]], dtype=[("index", "S5")]))
            handle.create_dataset("var", data=np.array([(b"id1",0), (b"id2",1)],
                                  dtype=[("index", "S5"), ("gene_symbols", "i4")]))
            handle.create_dataset("uns/gene_symbols_categories", data=np.array([b"G1", b"G2"]))
            matrix = handle.create_group("X")
            matrix.attrs["encoding-type"] = "csr_matrix"
            matrix["indptr"] = [0,2,4,6,8,10]
            matrix["indices"] = [0,1] * 5
            matrix["data"] = [1,4, -999,-999, 2,5, 3,6, 4,7]
            cells = pd.DataFrame({"barcode":["a","s","b","d"], "condition_role":["single","S_control","development","D_control"],
                                  "gemgroup":[1]*4,"condition":["A","","A+B",""],"library_umis":[7,5,11,9]})
            markers = pd.DataFrame({"stable_gene_id":["id1"], "norman_symbol":["G1"]})
            lanes = selected_lane_counts(handle, cells, markers).set_index("condition_role")
            self.assertEqual(lanes["id1"].to_dict(), {"single":2, "S_control":1, "development":4, "D_control":3})
            invalid = cells.copy()
            invalid.loc[0, "condition_role"] = "test"
            with self.assertRaisesRegex(ValueError, "four distinct"):
                selected_lane_counts(handle, invalid, markers)
