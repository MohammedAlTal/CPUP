import unittest

import numpy as np
import pandas as pd

from cdse_panel.grouping_control.grouping_priorities import grouping_priorities
from cdse_panel.grouping_control.selected_gene_maps import selected_gene_maps
from cdse_panel.target_holdout.matched_panel_scores import matched_panel_scores


class GroupingControlTest(unittest.TestCase):
    def test_exact_gene_reuse_and_shared_random_order_across_overlapping_folds(self):
        priorities = grouping_priorities(150)
        gene_sets = [np.arange(0, 140, 2), np.arange(1, 71)]
        for ids in gene_sets:
            slots = np.random.default_rng(18).permutation(ids).reshape(7, 10)
            selected, maps = selected_gene_maps(slots, priorities)
            assigned = selected[maps[:, np.searchsorted(selected, slots)]]
            np.testing.assert_array_equal(assigned[0], slots)
            np.testing.assert_array_equal(np.sort(assigned.reshape(500, -1), axis=1),
                                          np.broadcast_to(selected, (500, len(selected))))
            # Independently generate the seeded priorities and restrict them to this fold's gene IDs.
            direct = np.random.default_rng(np.random.SeedSequence([4480, 20261216, 123])).permutation(150)
            expected = selected[np.argsort(direct[selected])].reshape(7, 10)
            np.testing.assert_array_equal(assigned[123], expected)
            full = np.arange(5 * 150, dtype=float).reshape(5, 150) ** 1.3
            members = pd.DataFrame({"panel": np.repeat([f"COR{i}" for i in range(7)], 10),
                                    "gene_index": np.searchsorted(selected, slots.ravel())})
            scores = matched_panel_scores(full[:, selected], members, maps)
            np.testing.assert_allclose(scores[0], full[:, slots].mean(axis=-1))
            np.testing.assert_allclose(scores[123], full[:, expected].mean(axis=-1))
            np.testing.assert_allclose(scores.mean(axis=2), np.broadcast_to(full[:, selected].mean(axis=1),
                                                                             (len(scores), len(full))))

    def test_duplicate_markers_are_rejected(self):
        duplicated = np.arange(70).reshape(7, 10)
        duplicated[0, 0] = duplicated[1, 0]
        with self.assertRaisesRegex(ValueError, "70 distinct"):
            selected_gene_maps(duplicated, grouping_priorities(70))
