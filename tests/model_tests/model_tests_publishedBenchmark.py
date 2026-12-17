import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from cdse_panel.benchmark_evaluate import benchmark_evaluate
from cdse_panel.benchmark_gene_ridge import benchmark_gene_ridge
from cdse_panel.benchmark_metrics import benchmark_metrics
from cdse_panel.benchmark_ranking import benchmark_ranking


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results/published_benchmark"


class PublishedBenchmarkTests(unittest.TestCase):
    def test_distance_and_correlation_on_deltas(self):
        """Check Euclidean distance, sign, centering and the undefined no-change correlation."""
        control = np.array([0.3, 2., 4.])
        truth = np.array([[1., 3., 4.], [2., 0., 8.]])
        predicted = np.stack([control - 2 * (truth[0] - control), control])
        distance, cor = benchmark_metrics(predicted, truth, control)
        np.testing.assert_allclose(distance, np.sqrt(((truth - predicted) ** 2).sum(axis=1)))
        self.assertAlmostEqual(cor[0], -1.)
        self.assertTrue(np.isnan(cor[1]))

    def test_independent_augmented_least_squares(self):
        """Check ridge against a separate least squares implementation with a free intercept."""
        rng = np.random.default_rng(91)
        a, b, y = rng.normal(size=(3, 62, 7))
        qa, qb = rng.normal(size=(2, 12, 7))
        out = benchmark_gene_ridge(a, b, y, qa, qb)
        np.testing.assert_allclose(out, benchmark_gene_ridge(b, a, y, qb, qa))
        for k in range(7):
            x = np.column_stack([a[:, k] + b[:, k], abs(a[:, k] - b[:, k]), a[:, k] * b[:, k]])
            q = np.column_stack([qa[:, k] + qb[:, k], abs(qa[:, k] - qb[:, k]), qa[:, k] * qb[:, k]])
            design = np.column_stack([np.ones(62), (x - x.mean(axis=0)) / x.std(axis=0)])
            augmented = np.vstack([design, np.diag([0., 1., 1., 1.]) * np.sqrt(6.2)])
            beta = np.linalg.lstsq(augmented, np.r_[y[:, k] - x[:, 0], np.zeros(4)], rcond=None)[0]
            pred = q[:, 0] + beta[0] + ((q - x.mean(axis=0)) / x.std(axis=0)) @ beta[1:]
            np.testing.assert_allclose(pred, out[:, k], atol=1e-12)

    def test_compact_replay_and_invalid_split(self):
        """Rebuild all rankings and reject assigning a held-out double to training."""
        with np.load(BASE / "profiles.npz", allow_pickle=False) as data:
            profiles = pd.DataFrame(data["expression"], index=data["condition"], columns=data["genes"])
        splits = pd.read_csv(BASE / "splits.csv")
        published = pd.read_csv(BASE / "published-scores.csv", float_precision="round_trip")
        scores, _ = benchmark_evaluate(profiles, splits, published)
        summary = benchmark_ranking(scores).set_index("method")
        self.assertTrue(summary.n_rows.eq(310).all())
        self.assertTrue(summary.n_unique_pairs.eq(122).all())
        self.assertAlmostEqual(summary.loc["cdse_ridge", "l2"], 2.392257708980873)
        self.assertAlmostEqual(summary.loc["additive_model", "l2"], 2.7658072203116983)
        self.assertTrue(pd.isna(summary.loc["no_change", "pearson_rank"]))
        self.assertEqual(json.loads((BASE / "archive-audit.json").read_text())["matched_source_rows"], 2790)
        splits.loc[splits.train.eq("test").idxmax(), "train"] = "train"
        with self.assertRaises(ValueError):
            benchmark_evaluate(profiles, splits, published)

    def test_interaction_curve_replay(self):
        """Require all published operating points and the expected change of rank across FDPs."""
        from cdse_panel.benchmark_interaction_scores import benchmark_interaction_scores

        with np.load(BASE / "profiles.npz", allow_pickle=False) as data:
            profiles = pd.DataFrame(data["expression"], index=data["condition"], columns=data["genes"])
        splits = pd.read_csv(BASE / "splits.csv")
        source = pd.read_csv(BASE / "published-curves.csv", float_precision="round_trip")
        curves, audit = benchmark_interaction_scores(profiles, splits, source)
        self.assertEqual(len(curves), 909)
        self.assertEqual(audit["n_complete_labels"], 5035)
        self.assertEqual(audit["n_heldout_labels_per_split"], [2539, 2129, 2708, 1746, 3088])
        local = curves[curves.method == "cdse_ridge"].set_index("fdp")
        self.assertEqual(local.loc[0.1, "rank"], 1)
        self.assertEqual(local.loc[0.5, "rank"], 2)
        self.assertTrue(0.014 < local.loc[0.1, "tpr"] < 0.015)
        self.assertEqual(json.loads((BASE / "interaction-audit.json").read_text())["verified_curve_points"], 808)
