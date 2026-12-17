from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from cdse_panel.random_family_models.development_inputs import development_inputs
from cdse_panel.random_family_models.family_pair_losses import family_pair_losses


ROOT = Path(__file__).resolve().parents[1]


class RandomFamilyModels(unittest.TestCase):
    def test_replays_folds_and_per_pair_errors(self):
        with threadpool_limits(limits=1):
            for dataset, family in [("norman", "E_coresponse"), ("wessels", "D_nmf")]:
                data, pairs, parents = development_inputs(ROOT, dataset)
                reference = pd.read_csv(ROOT / f"results/family_models/{dataset}-development-common.csv.gz")
                mask = data["masked_families"] == family
                actual, differences = family_pair_losses(dataset, family, data, pairs, parents,
                                                          data["full_masked"][:, mask], data["half_masked"][:, :, :, mask],
                                                          reference)
                self.assertLess(max(differences.values()), 1e-10)
                ref = reference.loc[reference.family.eq(family)].copy()
                keys = ["target_a", "target_b", "development_fold"]
                for model in ["ridge", "ensemble"]:
                    ref["error"] = (ref[model] - ref.observed).abs() / ref.scale
                    expected = ref.groupby(keys).error.mean()
                    np.testing.assert_allclose(actual.set_index(keys).loc[expected.index, model + "_mae"], expected,
                                               atol=2e-11, rtol=1e-10)

    def test_untouched_pair_in_same_held_fold_ignores_other_held_outcomes(self):
        data, pairs, parents = development_inputs(ROOT, "norman")
        mask = data["masked_families"] == "A_manual"
        singles, halves = data["full_masked"][:, mask], data["half_masked"][:, :, :, mask]
        changed = {**data, "dev_anchor": data["dev_anchor"].copy()}
        held = np.flatnonzero(data["folds"] == 3)
        changed["dev_anchor"][held[1:]] += 10
        keys = ["target_a", "target_b", "development_fold"]
        index = (pairs[0][held[0]], pairs[1][held[0]], 3)
        with threadpool_limits(limits=1):
            loss1, _ = family_pair_losses("norman", "A_manual", data, pairs, parents, singles, halves, None)
            loss2, _ = family_pair_losses("norman", "A_manual", changed, pairs, parents, singles, halves, None)
        pd.testing.assert_series_equal(loss1.set_index(keys).loc[index], loss2.set_index(keys).loc[index])


if __name__ == "__main__":
    unittest.main()
