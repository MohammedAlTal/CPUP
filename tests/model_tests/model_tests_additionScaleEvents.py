import unittest

import numpy as np
import pandas as pd

from cdse_panel.addition_scales.persistent_events import persistent_events
from cdse_panel.addition_scales.scale_departures import scale_departures
from cdse_panel.addition_scales.scale_error_tables import scale_error_tables


class AdditionScaleEvents(unittest.TestCase):
    def test_cutoff_excludes_entire_held_fold_and_ties_stay_ordinary(self):
        folds = np.tile(np.arange(1, 6), 2)
        frame = pd.DataFrame({"program_id": "p", "pair_id": [str(i) for i in range(len(folds))],
                              "development_fold": folds, "negative_log_markers": 0, "negative_linear_markers": 0,
                              "observed_log": 0., "observed_cpm": 0., "log_scale": 2., "cpm_scale": 7.})
        for name in ["log_null_log", "unbounded_log_null_log", "linear_null_log"]:
            frame[name] = -4.
        for name in ["log_null_cpm", "linear_null_cpm"]:
            frame[name] = 7.
        frame.loc[0, "observed_log"] = 2.
        labels, cutoffs = scale_departures(frame)
        held = labels[labels.development_fold.eq(1)].sort_values("pair_id")
        self.assertEqual(held.log_on_log_direction.tolist(), ["above", "ordinary"])
        self.assertEqual(held.linear_on_cpm_direction.tolist(), ["ordinary", "ordinary"])
        self.assertEqual(cutoffs.loc[cutoffs.development_fold.eq(1), "log_on_log_cutoff"].item(), 2.)
        changed = frame.copy()
        changed.loc[folds == 1, "observed_log"] += 1000
        _, after = scale_departures(changed)
        pd.testing.assert_frame_equal(cutoffs.query("development_fold==1"), after.query("development_fold==1"))

    def test_persistence_requires_sign_agreement_across_every_selected_readout(self):
        frame = pd.DataFrame({"role": ["primary"] * 3, "pair_id": ["x","y","z"], "program_id": "p",
                              "endpoint_label": "Example", "any_clipped": False})
        for name in ["archived_log", "log_on_log", "linear_on_log", "log_on_cpm", "linear_on_cpm"]:
            frame[name+"_direction"] = "above"
            frame[name+"_residual"] = 2.
            frame[name+"_cutoff"] = 1.
        frame.loc[1, "linear_on_cpm_direction"] = "below"
        frame.loc[2, "log_on_cpm_direction"] = "ordinary"
        summary, named = persistent_events(frame)
        self.assertEqual(named.query("comparison=='strict'").pair_id.tolist(), ["x"])
        self.assertEqual(set(named.query("comparison=='native'").pair_id), {"x","z"})
        strict = summary.query("comparison=='strict' and direction=='above'").iloc[0]
        self.assertEqual((strict.reference_flips, strict.reference_other_mixed), (1, 1))

    def test_error_weights_pairs_equally_after_boundary_exclusion(self):
        frame = pd.DataFrame({"program_id": ["u","v","u","v"], "pair_id": ["1","1","2","2"],
                              "role":"primary","endpoint_label":"RNA","development_fold":[1,1,2,2],
                              "target_a":["a","a","b","b"],"target_b":"c","negative_log_markers":0,
                              "negative_linear_markers":[1,0,0,0]})
        for space in ["log","cpm"]:
            frame["observed_"+space] = 0
            frame[space+"_scale"] = 1
            frame["log_null_"+space] = 0
            frame["linear_null_"+space] = [900,2,2,6]
        summary = scale_error_tables(frame)["scale-errors.csv"]
        kept = summary.query("score_space=='log' and support=='common_feasible'").iloc[0]
        self.assertEqual((kept.n_pair_programs, kept.n_pairs, kept.delta_mae), (3, 2, 3))


if __name__ == "__main__":
    unittest.main()
