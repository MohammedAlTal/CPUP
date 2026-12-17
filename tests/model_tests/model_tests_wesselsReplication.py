import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from cdse_panel.fit_graph_forecasts import fit_graph_forecasts
from cdse_panel.replication_sum_only import replication_sum_only
from cdse_panel.variance_predictions import variance_predictions
from cdse_panel.wessels_ensemble import wessels_ensemble
from cdse_panel.wessels_measurements import wessels_measurements


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/wessels_replication"


class TestWesselsReplication(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = ROOT / "results/wessels_freeze"
        panels = json.loads((folder / "panels.json").read_text())
        cells = pd.read_csv(ROOT / "data/program-panels/thp1-review-v1/eligible-cells.csv.gz")
        cls.pairs = pd.read_csv(folder / "pairs.csv")
        cls.arrays = wessels_measurements(cells, cls.pairs, panels)
        cls.reference = wessels_ensemble(cls.arrays)["development_predictions"]

    def test_freeze_and_heldout_parents(self):
        """Each pair has four endpoint measurements and two complete parent-exclusion fits."""
        self.assertEqual(self.pairs.development_fold.value_counts().sort_index().tolist(), [28,27,27,27,27])
        archived = pd.read_csv(DATA / "ensemble.csv")
        pd.testing.assert_frame_equal(self.reference, archived, check_dtype=False, rtol=1e-12, atol=1e-12)
        held = pd.read_csv(DATA / "parent-holdouts.csv")
        self.assertTrue((held.holdout.eq(held.target_a) | held.holdout.eq(held.target_b)).all())
        self.assertEqual(held.holdout.nunique(), 24)
        self.assertTrue(held.groupby(["target_a","target_b","panel_id"]).holdout.nunique().eq(2).all())
        self.assertEqual(len(held), 1088)

    def test_heldout_outcomes_do_not_change_predictions(self):
        """Replace one validation fold's outcomes and resamples and recheck every estimator."""
        a = {k:v.copy() for k,v in self.arrays.items()}
        mask = a["folds"] == 2
        rng = np.random.default_rng(4549)
        a["doubles"][mask] = rng.normal(0,10,(mask.sum(),4))
        a["double_draws"][:,mask] = rng.normal(0,10,(300,mask.sum(),4))
        altered = wessels_ensemble(a)["development_predictions"]
        programs = tuple(a["panels"])
        graph = fit_graph_forecasts(a, altered, False, programs=programs, fold_sizes=(28,27,27,27,27))
        variance = variance_predictions(a, altered, programs=programs)
        for actual,name,drop in [(altered,"ensemble","observed_shift"),(graph["predictions"],"predictions","observed_shift"),
                                 (variance["predictions"],"variance-predictions","observed")]:
            expected = pd.read_csv(DATA / (name + ".csv"))
            check = actual.development_fold.eq(2)
            pd.testing.assert_frame_equal(actual.loc[check].drop(columns=drop), expected.loc[check].drop(columns=drop),
                                          check_dtype=False, rtol=1e-11, atol=1e-11)

    def test_entry_and_reference_checks(self):
        """Ensure one aggregation per pair, four variants and exact 81-map agreement."""
        summary = pd.read_csv(DATA / "metrics.csv")
        self.assertEqual(len(summary), 4*5*15)
        maps = pd.read_csv(DATA / "random-maps.csv")
        self.assertEqual(len(maps),81)
        random = summary.query("scenario == 'primary' and panel_id == 'overall' and model == 'random'")
        self.assertAlmostEqual(maps.standardized_mae.mean(), random.mae.item(), places=12)
        self.assertEqual(pd.read_csv(DATA / "arrays.csv").used.sum(),86)

    def test_sum_only_matches_an_independent_fit(self):
        """Recover the post hoc control by solving the standardized one-feature objective directly."""
        x = np.arange(40, dtype=float).reshape(10,4)
        x[:,1] = 3
        y = np.sin(x) + np.arange(10)[:,None]
        query = x[:3] + 5
        predicted = replication_sum_only(x, y, query)
        for j in range(4):
            spread = x[:,j].std() or 1
            center = x[:,j].mean()
            z = np.column_stack([np.ones(len(x)), (x[:,j]-center)/spread])
            design = np.vstack([z, [0, np.sqrt(.1*len(x))]])
            coef = np.linalg.lstsq(design, np.r_[y[:,j]-x[:,j],0], rcond=None)[0]
            expected = query[:,j] + coef[0] + coef[1]*(query[:,j]-center)/spread
            np.testing.assert_allclose(predicted[:,j], expected, atol=1e-12)
