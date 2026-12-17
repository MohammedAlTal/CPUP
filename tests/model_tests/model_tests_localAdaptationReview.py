import unittest

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from cdse_panel.local_adaptation_review.pair_bootstrap import pair_bootstrap
from cdse_panel.local_adaptation_review.recovery_bounds import recovery_bounds
from cdse_panel.local_adaptation_review.summarize_curve import BUDGETS, summarize_curve


class BudgetEvaluation(unittest.TestCase):
    def test_fixed_fold_counts_and_budgetwise_bounds(self):
        folds = np.array([1, 2, 2, 3, 3, 3])
        weights = pair_bootstrap(folds, draws=2000)
        np.testing.assert_allclose(weights.sum(axis=1), 1)
        for fold in set(folds):
            np.testing.assert_allclose(weights[:, folds == fold].sum(axis=1), np.mean(folds == fold))
        margins = np.column_stack([np.arange(6), np.arange(6)[::-1], np.full(6, 0.125)])
        bounds = recovery_bounds(margins, weights)
        self.assertAlmostEqual(bounds[-1], 0.125)
        pointwise = margins.mean(axis=0) - np.quantile(weights @ margins - margins.mean(axis=0), 0.95, axis=0)
        self.assertTrue(np.all(bounds <= pointwise + 1e-12))

    def test_sustained_crossing_uses_all_larger_budgets_and_matched_reference(self):
        index = pd.MultiIndex.from_product([BUDGETS, range(40), range(85)], names=["budget", "draw", "i"])
        rows = index.to_frame(index=False)
        rows["outer_fold"] = 1 + rows.i % 5
        rows["n_local"] = rows.budget.replace({"full": "68"}).astype(int)
        rows["pair_id"] = [f"A{i}+B{i}" for i in rows.i]
        offset = rows.i / 100
        rows["addition"] = 1.1 + offset
        rows["frozen_source"] = 1 + offset
        rows["archived_local_ensemble"] = 0.3 + offset
        rows["local"] = rows.addition.where(rows.budget.eq("0"), 0.5 + offset)
        adapted = {"0": 1, "1": .8, "2": .6, "4": .54, "8": .57, "16": .54,
                   "32": .53, "40": .528, "48": .526, "56": .524, "64": .52, "full": .51}
        rows["adapted"] = rows.budget.map(adapted) + offset
        rows = rows.sample(frac=1, random_state=10)
        with threadpool_limits(limits=1):
            tables = summarize_curve(rows)
        recovery = tables["recovery"].set_index("budget")
        self.assertEqual(set(recovery.first_sustained_budget), {"16"})
        self.assertEqual(set(recovery.first_supported_budget), {"16"})
        self.assertAlmostEqual(recovery.at["4", "recovery_fraction"], 0.92)
        self.assertAlmostEqual(recovery.at["8", "recovery_fraction"], 0.86)
        gains = tables["contrasts"].query("budget == '4'").set_index("comparator").gain
        self.assertAlmostEqual(gains["local"], -0.04)
        self.assertAlmostEqual(gains["addition"], 0.56)
        self.assertEqual(set(tables["parent-omission"].first_sustained_budget), {"16"})
        with self.assertRaisesRegex(ValueError, "same held-out pairs"):
            summarize_curve(rows.iloc[1:])


if __name__ == "__main__":
    unittest.main()
