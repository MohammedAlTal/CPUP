from hashlib import sha256
import unittest

import numpy as np
import pandas as pd

from cdse_panel.program_repeatability.partition_cells import GROUPS, SEEDS, partition_cells
from cdse_panel.program_repeatability.score_cell_half import score_cell_half
from cdse_panel.response_half_mask import response_half_mask


class HalfCellMeasurement(unittest.TestCase):
    def test_grouped_membership_reconstructs_each_lane_stratified_assignment(self):
        cells = pd.DataFrame({"barcode": [f"b{i:02d}" for i in range(24)],
                              "condition_role": np.repeat(["single", "S_control", "development", "D_control"], 6),
                              "condition": np.repeat(["X", "", "X+Y", ""], 6),
                              "gemgroup": np.tile([1, 2, 1, 2, 1, 2], 4)})
        original = {role: {"n_cells": len(group), "barcode_sha256": sha256(
                    "".join(group.barcode + "\n").encode()).hexdigest()} for role, group in cells.groupby("condition_role")}
        blocks = cells.groupby(GROUPS, sort=True).indices.values()
        first = response_half_mask(len(cells), blocks, 4480)
        prior = {}
        for name, keep in [("A", first), ("B", ~first)]:
            part = cells.loc[keep]
            prior[name] = {"cell_counts": part.condition_role.value_counts().to_dict(),
                           "sorted_barcodes_sha256": sha256("".join(part.barcode + "\n").encode()).hexdigest()}
        encoded, receipts = partition_cells(cells.sample(frac=1, random_state=25), original, prior)
        for bit, seed in enumerate(SEEDS):
            expected = response_half_mask(len(cells), blocks, seed)
            np.testing.assert_array_equal((encoded.split_pattern.to_numpy() & (1 << bit)) != 0, expected)
            self.assertEqual(sum(receipts[str(seed)]["A"]["cell_counts"].values()), int(expected.sum()))

    def test_half_uses_frozen_full_single_scales(self):
        group = pd.DataFrame({"condition_role": ["single", "single", "S_control", "development", "D_control"],
                              "condition": ["X", "Y", "", "X+Y", ""], "gemgroup": [1]*5,
                              "library_umis": [1000000]*5, "g": [10, 20, 5, 12, 7]})
        markers = pd.DataFrame([{"stable_gene_id":"g", "program_id":"p", "weight":1.0}])
        endpoints = pd.DataFrame([{"program_id":"p", "role":"primary", "endpoint_label":"P", "marker_count":1}])
        pairs = pd.DataFrame([{"pair_id":"X+Y", "target_a":"X", "target_b":"Y", "development_fold":1}])
        scales = pd.DataFrame([{"program_id":"p", "log_scale":3.0, "cpm_scale":8.0}]).set_index("program_id")
        row = score_cell_half(group, markers, endpoints, pairs, scales).iloc[0]
        log_level = 7.05 * (10.05 / 5.05) * (20.05 / 5.05) - .05
        self.assertAlmostEqual(row.log_on_cpm_residual, (12 - log_level) / 8)
        self.assertAlmostEqual(row.linear_on_cpm_residual, (12 - 27) / 8)
        self.assertAlmostEqual(row.log_on_log_residual, np.log2(12.05 / (log_level + .05)) / 3)
        self.assertAlmostEqual(row.linear_on_log_residual, np.log2(12.05 / 27.05) / 3)


if __name__ == "__main__":
    unittest.main()
