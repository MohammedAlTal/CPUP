import unittest

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from cdse_panel.group_adaptation_review.group_error_arrays import group_error_arrays
from cdse_panel.group_adaptation_review.group_recovery import group_recovery
from cdse_panel.local_adaptation.budgets import BUDGETS
from cdse_panel.local_adaptation_review.pair_bootstrap import pair_bootstrap
from cdse_panel.rotation_visuals.panel_labels import GROUPS


class GroupAdaptationReview(unittest.TestCase):
    def test_joint_lower_bounds_match_direct_bootstrap_and_recovery_edge_cases(self):
        rng = np.random.default_rng(993)
        n = 100
        folds = np.tile(np.arange(1, 6), n // 5)
        g, k = len(GROUPS), len(BUDGETS)
        source = 1.2 + rng.uniform(0, 0.3, (n, g))
        local = source - 0.4
        local[:, 0] = source[:, 0] + 0.13  # Nonpositive source-to-local gap.
        slopes = np.linspace(0, 1, k)[None, :, None]
        gains = (source - local)[:, None] * slopes
        adapted = (source[:, None] - gains).transpose(0, 2, 1)
        adapted[:, 1, -1] = source[:, 1]  # Last point misses, so no sustained crossing.
        adapted[:, 2:, 1:] += rng.normal(0, 0.08, (n, g-2, k-1))
        local_curve = np.broadcast_to(local[:, :, None], adapted.shape)
        fixed = np.broadcast_to(source[:, :, None], adapted.shape)
        losses = np.stack([adapted, local_curve, fixed, fixed], axis=-1)
        draws = np.broadcast_to(losses.mean(axis=0), (40, g, k, 4))
        with threadpool_limits(limits=1):
            summary, curve = group_recovery(folds, losses, draws)
            weights = pair_bootstrap(folds)
            target = 0.1 * source + 0.9 * local
            margins = target[:, :, None] - adapted
            boot = np.einsum("bp,pgk->bgk", weights, margins)
        mean = margins.mean(axis=0)
        spread = boot.std(axis=0, ddof=1)
        z = np.divide(boot-mean, spread, out=np.zeros_like(boot), where=spread > 1e-12)
        lower = mean - np.quantile(z.max(axis=(1, 2)), 0.95) * spread
        self.assertEqual(summary.iloc[0].first_sustained_budget, "undefined")
        self.assertEqual(summary.iloc[1].first_supported_budget, "unreached")
        self.assertTrue(curve.iloc[:k].n_draws_at_target.isna().all())
        observed = curve.simultaneous_lower.to_numpy().reshape(g, k)
        np.testing.assert_allclose(observed[1:], lower[1:], atol=1e-12)
        valid = curve.dropna(subset=["simultaneous_lower"])
        self.assertTrue((valid.simultaneous_lower <= valid.within_group_lower + 1e-12).all())
        self.assertEqual(summary.full_n_local_min.unique().tolist(), [80])

    def test_matched_pairs_are_aligned_across_all_groups_and_training_draws(self):
        ids = [f"P{i:03}" for i in range(85)]
        keys = ["endpoint_group", "budget", "draw", "pair_id"]
        frame = pd.MultiIndex.from_product([list(GROUPS), BUDGETS, range(40), ids], names=keys).to_frame(index=False)
        ranks = frame.pair_id.str.slice(1).astype(int)
        frame["outer_fold"] = 1 + ranks % 5
        frame["n_programs"] = frame.endpoint_group.map({name: spec[2] for name, spec in GROUPS.items()})
        frame["n_local"] = frame.budget.replace({"full": "68"}).astype(int)
        frame["addition"] = 0.8 + ranks / 500
        frame["frozen_source"] = frame.addition + 0.1
        frame["local"] = frame.addition - frame.n_local / 300
        frame["adapted"] = frame.frozen_source - frame.n_local / 225
        shuffled = frame.sample(frac=1, random_state=93)
        folds, pairs, draws = group_error_arrays(shuffled)
        self.assertEqual(pairs.shape, (85, len(GROUPS), len(BUDGETS), 4))
        self.assertEqual(folds[:17].tolist(), [1]*17)
        np.testing.assert_allclose(draws[0], pairs.mean(axis=0))
        with self.assertRaisesRegex(ValueError, "every draw"):
            group_error_arrays(shuffled.iloc[1:])
        wrong = shuffled.copy()
        wrong.iloc[0, wrong.columns.get_loc("n_local")] = -1
        with self.assertRaisesRegex(ValueError, "local label count"):
            group_error_arrays(wrong)


if __name__ == "__main__":
    unittest.main()
