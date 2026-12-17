import unittest

import numpy as np

from cdse_panel.guide_panel_models.fixed_truth_design import fixed_truth_design
from cdse_panel.guide_panel_models.forecast_guide_view import forecast_guide_view


class GuidePanelModels(unittest.TestCase):
    def test_fixed_truth_and_depth_are_shared_across_input_composition(self):
        rng = np.random.default_rng(454)
        n = 11
        hidden = np.array([f"p{i}" for i in range(30)])
        design = {"hidden": hidden, "scale": np.arange(1,31), "assay_scale": np.array([[1.,2.],[3.,4.]])}
        counts = rng.integers(12,20,size=(2,2,n))
        raw = {"hidden_programs":hidden, "fixed_truth":rng.normal(size=(2,2,n,30)),
               "fixed_measured":rng.normal(size=(2,2,2,n,2,2)), "pair_ids":np.arange(n),
               "fixed_input_cells":counts, "fixed_truth_cells":counts+3}
        fit, views = fixed_truth_design(design, raw)
        for order in range(2):
            for mix in range(2):
                idx = 2*order+mix
                np.testing.assert_array_equal(fit["truth"][idx], raw["fixed_truth"][order]/design["scale"])
                np.testing.assert_array_equal(fit["measured"][idx], raw["fixed_measured"][order,:,mix]/design["assay_scale"])
                np.testing.assert_array_equal(views["truth_cells"][idx],counts[order]+3)
                np.testing.assert_array_equal(views["input_cells"][idx], counts[order])

    def test_reciprocal_predictions_ignore_held_hidden_outcomes(self):
        rng = np.random.default_rng(1237)
        folds = np.tile(np.arange(1,6),6)
        n, p = len(folds), 4
        inputs = {"folds":folds,"pair_ids":np.arange(n),"panels":["original","cell_cycle"],
                  "scenarios":["guide_swapped"],"input_cells":np.full((1,2,n),40),"truth_cells":np.full((1,2,n),60)}
        design = {"hidden":np.arange(p),"base":rng.normal(size=(21,n,p,3)),
                  "common":rng.normal(size=(21,n,6)),"cycle_parents":rng.normal(size=(21,n,6)),
                  "scale":np.arange(1.,p+1.),"truth":rng.normal(size=(1,2,n,p)),
                  "measured":rng.normal(size=(1,2,n,2,2))}
        frame = forecast_guide_view("guide_swapped", 0, design, inputs)
        np.testing.assert_array_equal(frame.query("assay=='none'").observed, (design["truth"][0,1]*design["scale"]).ravel())
        self.assertTrue((frame.input_order==2).all() and (frame.truth_order==1).all())
        altered = design["truth"].copy()
        altered[:, :, folds==3] += 830.
        changed = forecast_guide_view("guide_swapped", 0, {**design,"truth":altered}, inputs)
        cols = [k for k in frame if k.startswith("matched_") or k in ("ridge","ensemble")]
        np.testing.assert_array_equal(frame.loc[frame.development_fold==3,cols],
                                      changed.loc[changed.development_fold==3,cols])
