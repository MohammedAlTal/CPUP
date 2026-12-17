from pathlib import Path
import json
import unittest

import numpy as np
import pandas as pd

from cdse_panel.ensemble_display import PRIMARY_PROGRAMS
from cdse_panel.fit_graph_forecasts import fit_graph_forecasts
from cdse_panel.graph_neighbors import graph_neighbors
from cdse_panel.graph_random_maps import graph_random_maps
from cdse_panel.graph_relationships import graph_relationships
from cdse_panel.variance_inputs import variance_inputs


ROOT = Path(__file__).resolve().parents[1]


class GraphGuided(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.arrays, cls.reference, _ = variance_inputs(ROOT / "results")
        cls.output = fit_graph_forecasts(cls.arrays, cls.reference, include_parents=False)

    def test_hidden_doubles_cannot_change_weights_tuning_or_forecasts(self):
        """Replace every held-out response and cell resample and verify the fold remains invariant."""
        rng = np.random.default_rng(49)
        for k in range(1, 6):
            held = self.arrays["folds"] == k
            changed = {key: value.copy() for key, value in self.arrays.items()}
            changed["doubles"][held] = rng.normal(0, 1000, (held.sum(), 4))
            changed["double_draws"][:, held] = rng.normal(0, 1000, (300, held.sum(), 4))
            refit = fit_graph_forecasts(changed, self.reference, include_parents=False)
            for name in ("neighbors", "tuning"):
                mask = self.output[name].holdout.eq(f"fold_{k}")
                pd.testing.assert_frame_equal(self.output[name].loc[mask], refit[name].loc[mask], check_exact=True)
            mask = self.output["predictions"].development_fold.eq(k)
            cols = self.output["predictions"].columns.drop("observed_shift")
            pd.testing.assert_frame_equal(self.output["predictions"].loc[mask, cols],
                                          refit["predictions"].loc[mask, cols], check_exact=True)

    def test_nested_neighbor_membership_and_noise_votes(self):
        """Compute each training correlation independently and confirm every fold's strongest partner."""
        edges = self.output["neighbors"]
        for (name, inner), sub in edges.groupby(["holdout", "inner_fold"]):
            held = int(name.split("_")[1])
            train = ~np.isin(self.arrays["folds"], [held, inner])
            self.assertTrue(sub.training_pairs.eq(train.sum()).all())
            rho = pd.DataFrame(self.arrays["doubles"][train], columns=PRIMARY_PROGRAMS).corr(method="spearman")
            for panel, members in sub.groupby("panel_id"):
                candidates = rho[panel].drop(index=panel)
                self.assertEqual(candidates.abs().idxmax(), members.loc[members.selected, "neighbor"].item())
                np.testing.assert_allclose(candidates.loc[members.neighbor].to_numpy(), members.rho, atol=1e-12)
                self.assertAlmostEqual(members.vote_share.sum(), 1)
        measured = self.arrays["doubles"]
        draws = np.repeat(measured[None], 20, axis=0)
        _, selected, weights = graph_neighbors(measured, draws)
        np.testing.assert_array_equal(weights, np.eye(4)[selected])

    def test_random_reference_averages_losses_before_comparison(self):
        """Check exact enumeration against probability averaging at the individual and edge levels."""
        data = self.output["predictions"]
        maps = graph_random_maps(data)
        self.assertEqual(len(maps.drop_duplicates(list(PRIMARY_PROGRAMS))), 81)
        target = data[["candidate_1", "candidate_2", "candidate_3"]].sub(data.observed_shift, axis=0)
        reference = target.abs().div(data.scale, axis=0).to_numpy().mean()
        self.assertAlmostEqual(maps.standardized_mae.mean(), reference)
        edges = graph_relationships(data, draws=10)["relationships"]
        self.assertAlmostEqual(maps.mean_absolute_gap.mean(), edges.query("model=='random'").absolute_gap.mean())

    def test_cell_example_matches_all_frozen_shifts(self):
        """Rebuild each marker shift from the example's full groups and their lane-matched controls."""
        folder = ROOT / "data/program-panels/k562-review-v1"
        cells = pd.read_csv(folder / "graph-example-cells.csv.gz")
        panels = json.loads((folder / "panels.json").read_bytes())["panels"]
        source = self.reference.query("target_a=='DUSP9' and target_b=='SNAI1'").set_index("panel_id")
        for label, control, col in (("DUSP9", "S control", "single_a_score"),
                                    ("SNAI1", "S control", "single_b_score"),
                                    ("DUSP9 + SNAI1", "D control", "observed_shift")):
            values = cells.loc[cells.group.eq(label)]
            pool = cells.loc[cells.group.eq(control)].groupby("gemgroup").sum(numeric_only=True)
            weights = values.groupby("gemgroup").library_umis.sum() / values.library_umis.sum()
            for panel in panels:
                if panel["role"] != "primary":
                    continue
                genes = panel["markers"]
                normalized = pool[genes].div(pool.library_umis, axis=0)
                baseline = normalized.mul(weights, axis=0).sum() * 1e6
                expression = values[genes].sum() / values.library_umis.sum() * 1e6
                estimate = np.log2((expression + .05) / (baseline + .05)).mean()
                self.assertAlmostEqual(estimate, source.at[panel["id"], col], places=11)
