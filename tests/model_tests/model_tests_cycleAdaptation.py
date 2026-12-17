import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from cdse_panel.local_adaptation.adaptation_inputs import adaptation_inputs


ROOT = Path(__file__).resolve().parents[1]


class CycleAdaptation(unittest.TestCase):
    def test_named_program_errors_match_separate_least_squares_fits(self):
        archive = ROOT / "results/cycle_adaptation/program-pair-errors.csv.gz"
        slices = []
        for rows in pd.read_csv(archive, dtype={"budget": str}, chunksize=50000):
            keep = rows.outer_fold.eq(2) & rows.draw.eq(17) & rows.budget.isin(["32", "full"])
            slices.append(rows.loc[keep])
        scores = pd.concat(slices).set_index(["assay", "budget", "panel_id", "pair_id"], verify_integrity=True)
        source_ids = pd.read_csv(ROOT / "results/group_adaptation/group-roster.csv")
        expected_ids = source_ids.loc[source_ids.endpoint_group.eq("Cell cycle and DNA repair"), "panel_id"]
        self.assertEqual(set(scores.index.get_level_values("panel_id")), set(expected_ids))
        for source, destination, assay, data, orders, x, y, prior, _ in adaptation_inputs(ROOT, destinations=("norman",)):
            self.assertEqual((source, destination), ("wessels", "norman"))
            pair_index = pd.Index(data["pair_ids"])
            ordered = orders.loc[orders.outer_fold.eq(2) & orders.draw.eq(17)].sort_values("position")
            train_order = pair_index.get_indexer(ordered.pair_id)
            held = np.flatnonzero(data["folds"] == 2)[:2]
            program_index = pd.Index(data["hidden"])
            for budget in ("32", "full"):
                train = train_order[:32] if budget == "32" else train_order
                for program in expected_ids:
                    j = program_index.get_loc(program)
                    error = np.zeros((len(held), 2))
                    for h in (0, 1):
                        features = x[h, train, j]
                        design = np.column_stack((np.ones(len(train)), features))
                        held_x = np.column_stack((np.ones(len(held)), x[h, held, j]))
                        penalty = np.column_stack((np.zeros(11), np.eye(11) * np.sqrt(.1 * len(train))))
                        residual = y[h, train, j, None] - prior[h, train, j]
                        coefficients = np.linalg.lstsq(np.vstack((design, penalty)),
                                                       np.vstack((residual, np.zeros((11, 2)))), rcond=None)[0]
                        prediction = prior[h, held, j] + held_x @ coefficients
                        error += np.abs(prediction - y[h, held, j, None]) / 2
                    index = [(assay, budget, program, pair_index[i]) for i in held]
                    np.testing.assert_allclose(error, scores.loc[index, ["adapted", "local"]], atol=1e-10, rtol=0)
