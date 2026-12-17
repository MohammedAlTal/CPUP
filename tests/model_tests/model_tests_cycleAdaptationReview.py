import unittest

import numpy as np
from threadpoolctl import threadpool_limits

from cdse_panel.cycle_adaptation_review.program_recovery import program_recovery
from cdse_panel.local_adaptation.budgets import BUDGETS
from cdse_panel.local_adaptation_review.pair_bootstrap import pair_bootstrap


class CycleAdaptationReview(unittest.TestCase):
    def test_undefined_ratio_retains_margin_and_paired_uncertainty(self):
        rng = np.random.default_rng(451)
        folds = np.repeat(np.arange(1, 6), 15)
        p, k = 7, len(BUDGETS)
        programs = [f"program_{i}" for i in range(p)]
        fixed = rng.uniform(1, 2, (len(folds), p, 1))
        gaps = np.linspace(-0.1, 0.6, p)[None, :, None]
        progress = np.linspace(0, 1, k)[None, None, :]
        local = fixed - gaps * progress
        adapted = local + rng.normal(0, .01, local.shape) * progress
        adapted[:, -1, -1] = fixed[:, -1, 0]  # A last-budget miss invalidates a sustained crossing.
        addition = np.broadcast_to(fixed + 0.2, local.shape)
        reference = np.broadcast_to(fixed, local.shape)
        scores = np.stack([adapted, local, addition, reference], axis=-1)
        draws = np.broadcast_to(scores.mean(axis=0), (40, *scores.shape[1:]))
        with threadpool_limits(limits=1):
            summary, curves = program_recovery(folds, programs, scores, draws)
            weights = pair_bootstrap(folds)
            expected = .1 * fixed + .9 * local[:, :, -1:] - adapted
            means = expected.mean(axis=0)
            boot = np.einsum("dn,npk->dpk", weights, expected)
            sd = boot.std(axis=0, ddof=1)
            norm = np.divide(boot-means, sd, where=sd>1e-12, out=np.zeros_like(boot))
            joint = means - np.quantile(norm.max(axis=(1, 2)), .95) * np.where(sd>1e-12, sd, 0)
            panel = 2
            delta = adapted[:, panel, -1] - local[:, panel, -1]
            lo, hi = np.quantile(weights @ delta, [.025, .975])
        self.assertEqual((summary.iloc[0].first_sustained_budget, summary.iloc[0].first_supported_budget),
                         ("undefined", "undefined"))
        self.assertEqual(summary.iloc[-1].first_sustained_budget, "unreached")
        self.assertTrue(np.isnan(summary.iloc[0].recovery_fraction))
        self.assertTrue(np.isfinite(summary.iloc[0].arithmetic_margin))
        np.testing.assert_allclose(curves.arithmetic_margin.to_numpy().reshape(p,k), means)
        np.testing.assert_allclose(curves.simultaneous_lower.to_numpy().reshape(p,k), joint, atol=1e-12)
        row = summary.iloc[panel]
        np.testing.assert_allclose([row.adapted_minus_local, row.adapted_minus_local_ci_low,
                                    row.adapted_minus_local_ci_high], [delta.mean(), lo, hi], atol=1e-13)
        np.testing.assert_allclose(summary.adapted_minus_addition, (adapted-addition)[:, :, -1].mean(axis=0))
        self.assertTrue(np.all(summary.budget.eq("full")))


if __name__ == "__main__":
    unittest.main()
