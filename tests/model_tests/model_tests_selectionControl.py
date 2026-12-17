import unittest

import numpy as np
import pandas as pd

from cdse_panel.grouping_control.grouping_priorities import grouping_priorities
from cdse_panel.grouping_control.selected_gene_maps import selected_gene_maps
from cdse_panel.selection_control.shuffled_pool_profiles import shuffled_pool_profiles
from cdse_panel.selection_control.variance_markers import variance_markers
from cdse_panel.target_holdout.matched_panel_scores import matched_panel_scores


class SelectionControlTest(unittest.TestCase):
    def test_population_variance_and_stable_id_ties_with_held_single_excluded(self):
        ids = np.array([f"G{i:03d}" for i in reversed(range(75))])
        amplitudes = np.ones(75)
        amplitudes[:2] = [10, 5]
        profiles = np.array([[-1], [0], [1], [0]]) * amplitudes
        profiles[3, 2] = 1000
        ranked, variances = variance_markers(profiles[:3], ids)
        np.testing.assert_allclose(variances, 2 * amplitudes**2 / 3)
        np.testing.assert_array_equal(ids[ranked], [ids[0], ids[1], *sorted(ids[2:])[:68]])
        self.assertNotIn(2, ranked)
        self.assertEqual(variance_markers(profiles, ids)[0][0], 2)

    def test_shared_priorities_reproduce_means_and_prior_shuffle_for_any_marker_order(self):
        rng = np.random.default_rng(671)
        shifts = rng.normal(size=(9, 88))
        priorities = grouping_priorities(shifts.shape[1])[:4]
        for pool in (np.arange(5, 75), np.arange(14, 84)):
            slots = rng.permutation(pool).reshape(7, 10)
            profiles = shuffled_pool_profiles(shifts, slots.ravel(), priorities)
            self.assertEqual(profiles.shape, (4, 9, 7))
            for row, ranks in zip(profiles, priorities):
                groups = pool[np.argsort(ranks[pool])].reshape(7, 10)
                np.testing.assert_allclose(row, shifts[:, groups].mean(axis=-1), rtol=1e-13, atol=1e-14)
            selected, old_maps = selected_gene_maps(slots, priorities)
            members = pd.DataFrame({"panel": np.repeat(np.arange(7), 10),
                                    "gene_index": np.searchsorted(selected, slots.ravel())})
            old = matched_panel_scores(shifts[:, selected], members, old_maps)
            np.testing.assert_array_equal(profiles, old[1:])
