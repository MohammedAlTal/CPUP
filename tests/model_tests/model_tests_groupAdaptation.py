import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from cdse_panel.cross_panel_review.endpoint_groups import endpoint_groups
from cdse_panel.group_adaptation.hidden_group_roster import hidden_group_roster
from cdse_panel.local_adaptation.adaptation_inputs import adaptation_inputs

ROOT = Path(__file__).resolve().parents[1]


class GroupAdaptation(unittest.TestCase):
    def test_group_assignment_excludes_measured_anchors_and_rejects_repeated_ids(self):
        names = endpoint_groups().drop(["g1s_replication", "glycolytic_enzymes"]).index
        groups = hidden_group_roster(names[::-1])
        self.assertEqual(list(groups.index), list(names[::-1]))
        self.assertEqual(groups.loc["oxphos_complex_V", "endpoint_group"], "Respiration and mitochondria")
        with self.assertRaises(ValueError):
            hidden_group_roster(names.append(names[:1]))
        with self.assertRaises(ValueError):
            hidden_group_roster(names[:-1])
        with self.assertRaises(ValueError):
            hidden_group_roster(names.drop("cellcycle_S").append(pd.Index(["g1s_replication"])))

    def test_archived_group_maes_against_separate_scalar_fits(self):
        # Read only one outer fold, training draw and budget from the scored archive.
        path = ROOT / "results/group_adaptation/group-pair-errors.csv.gz"
        sampled_rows = []
        for frame in pd.read_csv(path, chunksize=50000, dtype={"budget": str}):
            match = frame.outer_fold.eq(2) & frame.draw.eq(19) & frame.budget.eq("48")
            sampled_rows.append(frame.loc[match])
        scored = pd.concat(sampled_rows).set_index(["destination", "assay", "pair_id", "endpoint_group"])
        for _, destination, assay, data, orders, x, truth, anchors, _ in adaptation_inputs(ROOT):
            ids = pd.Index(data["pair_ids"])
            support_ids = orders.loc[orders.outer_fold.eq(2) & orders.draw.eq(19)].sort_values("position").pair_id
            support = ids.get_indexer(support_ids.iloc[:48])
            held = np.flatnonzero(data["folds"] == 2)[:3]
            groups = endpoint_groups().loc[data["hidden"], "endpoint_group"].to_numpy()
            sparse_errors = np.empty((2, len(held), len(groups), 2))
            for i in range(2):
                for j in range(len(groups)):
                    design = np.column_stack((np.ones(len(support)), x[i, support, j]))
                    held_design = np.column_stack((np.ones(len(held)), x[i, held, j]))
                    penalty = np.column_stack((np.zeros(11), np.eye(11) * np.sqrt(.1 * len(support))))
                    for m in range(2):
                        residual = truth[i, support, j] - anchors[i, support, j, m]
                        beta = np.linalg.lstsq(np.vstack((design, penalty)), np.r_[residual, np.zeros(11)],
                                               rcond=None)[0]
                        predicted = anchors[i, held, j, m] + held_design @ beta
                        sparse_errors[i, :, j, m] = abs(predicted - truth[i, held, j])
            for g in np.unique(groups):
                expected = sparse_errors[:, :, groups == g, :].mean(axis=(0, 2))
                index = [(destination, assay, name, g) for name in ids[held]]
                np.testing.assert_allclose(scored.loc[index, ["adapted", "local"]], expected, atol=1e-10, rtol=0)
