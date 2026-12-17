from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from scipy import sparse

from cdse_panel.family_inputs.condition_shifts import condition_shifts
from cdse_panel.random_family_features.eligible_genes import eligible_genes
from cdse_panel.random_family_features.marker_permutation import marker_permutation
from cdse_panel.random_family_features.matching_strata import matching_strata
from cdse_panel.random_family_features.parent_shifts import parent_shifts
from cdse_panel.random_family_features.single_totals import single_totals


ROOT = Path(__file__).resolve().parents[1]


class RandomFamilyFeatures(unittest.TestCase):
    def test_bijection_reuses_the_same_donor_at_every_membership(self):
        for screen in ["norman", "wessels"]:
            qc = eligible_genes(ROOT, screen)
            ids = qc.index.to_numpy(dtype=str)
            strata = matching_strata(ids, qc[f"{screen}_detection_fraction"].to_numpy(),
                                     np.log2(1 + qc[f"{screen}_control_cpm"].to_numpy()))
            self.assertEqual(len(strata), 128)
            self.assertEqual({len(group) for group in strata}, {55, 56})
            for group in strata:
                np.testing.assert_array_equal(ids[group], np.sort(ids[group]))
            draw = marker_permutation(screen, 1, strata)
            np.testing.assert_array_equal(marker_permutation(screen, 1, strata), draw)
            np.testing.assert_array_equal(marker_permutation(screen, 0, strata), np.arange(len(qc)))
            self.assertFalse(np.array_equal(marker_permutation(screen, 2, strata), draw))
            for group in strata:
                np.testing.assert_array_equal(np.sort(draw[group]), np.sort(group))
            members = pd.read_csv(ROOT / f"results/family_inputs/{screen}-memberships.csv")
            masked = members.loc[members.masked_input & members.role.eq("family")]
            positions = qc.index.get_indexer(masked.stable_gene_id)
            self.assertGreaterEqual(positions.min(), 0)
            self.assertEqual(len(np.unique(positions)), len(np.unique(draw[positions])))
            families = sorted(masked.family.unique())
            group_sets = [set(positions[masked.family == family]) for family in families]
            for left in group_sets:
                for right in group_sets:
                    self.assertEqual(len(left & right), len(set(draw[list(left)]) & set(draw[list(right)])))

    def test_integer_complement_reproduces_lane_weighted_rna(self):
        targets = np.repeat(["one", "two", "ref"], 8)
        lanes = np.tile(np.repeat(["L1", "L2"], 4), 3)
        counts = sparse.csr_matrix(np.random.default_rng(11).integers(0, 30, size=(len(targets), 6)))
        cells = pd.DataFrame({"condition": targets, "condition_role": np.where(targets == "ref", "S_control", "single"),
                              "gemgroup": lanes, "library_umis": np.asarray(counts.sum(axis=1)).ravel() + 15})
        full = np.ones(len(cells), dtype=bool)
        half = np.arange(len(cells)) % 2 == 1
        _, _, total = single_totals(cells, counts, full)
        _, _, apart = single_totals(cells, counts, half)
        cache = {key: np.stack([total[key], *[apart[key]] * 10]) for key in total}
        measured = parent_shifts(cache)
        for view, mask in enumerate([full, half, ~half]):
            _, expected = condition_shifts(cells, counts, mask, "single", "S_control")
            np.testing.assert_allclose(measured[view], expected, atol=1e-14, rtol=0)


if __name__ == "__main__":
    unittest.main()
