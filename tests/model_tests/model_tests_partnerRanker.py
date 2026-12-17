"""Independent checks of the partner-conditioned estimator, using small synthetic profiles."""

from itertools import combinations
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from cdse_panel.retrieval_features import retrieval_features
from cdse_panel.retrieval_fit import FEATURES, retrieval_fit
from cdse_panel.retrieval_memory import retrieval_memory
from cdse_panel.retrieval_splits import retrieval_splits


class PartnerRanker(TestCase):
    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(151)
        cls.singles = rng.normal(size=(10, 16))
        cls.control = rng.uniform(1, 8, 16)
        cls.pairs = rng.permutation(np.array(list(combinations(range(10), 2))))[:30]
        cls.effects = cls.singles[cls.pairs].sum(axis=1) + rng.normal(size=(30, 16))
        cls.folds = np.arange(30) % 5 + 1
        cls.train = cls.folds != 1

    def test_known_other_parent_cosines_and_prior(self):
        """Check matched weights, shrinkage and the fallback when neither parent has history."""
        singles = np.array([[1, 0], [0, 1], [0, 2], [0, -1], [0, 0], [1, 1], [-1, 1]], float)
        history = np.array([[2, 0], [0, 3], [4, 1], [2, 3]])
        residual = np.array([[3, 1], [-2, 2], [1, -4], [7, 5]], float)
        query = np.array([[0, 1], [5, 6]])
        out = retrieval_memory(singles, history, residual, query)
        # The matching partner is parallel, antiparallel, orthogonal, or unrelated.
        for start, weights in [(3, [1, 1, 1, 0]), (7, [1, np.exp(-4), np.exp(-2), 0])]:
            pooled = np.array(weights) + 2 / len(history)
            signed = np.average(residual, axis=0, weights=pooled)
            size = np.average(abs(residual), axis=0, weights=pooled)
            sd = np.sqrt(np.average((residual - signed) ** 2, axis=0, weights=pooled))
            np.testing.assert_allclose(out[0, :, start:start+3], np.stack([signed, size, sd], axis=1))
            np.testing.assert_allclose(out[0, :, start+3], sum(weights))
            np.testing.assert_allclose(out[1, :, start:start+3], out[1, :, :3])
            np.testing.assert_array_equal(out[1, :, start+3], 0)
        with self.assertRaises(ValueError):
            retrieval_memory(singles, history, residual, np.array([[0, 2]]))

    def test_swapping_each_parent_preserves_learned_scores_and_directions(self):
        """Reverse different subsets of training and query pairs, retaining the same fold positions."""
        train = self.pairs[self.train].copy()
        query = self.pairs[~self.train].copy()
        inputs = self.singles, self.control
        outcomes = self.effects[self.train]
        original = retrieval_fit(*inputs, train, outcomes, query, archive=True)
        train[::2] = train[::2, ::-1]
        query[1::2] = query[1::2, ::-1]
        swapped = retrieval_fit(*inputs, train, outcomes, query, archive=True)
        self.assertEqual(original[2], swapped[2])
        for key in FEATURES:
            np.testing.assert_array_equal(original[0][key], swapped[0][key])
            np.testing.assert_array_equal(original[1][key], swapped[1][key])
        # The reference archive uses ordered float32 accumulation for the additive baseline.
        np.testing.assert_allclose(original[3], swapped[3], atol=2e-6, rtol=1e-6)

    def test_ablation_boundaries_and_tail_order(self):
        """Keep matched memories out of controls and preserve the pair–gene order of both tails."""
        train = self.pairs[self.train]
        query = self.pairs[~self.train]
        residual = self.effects[self.train] - self.singles[train].sum(axis=1)
        memory = retrieval_memory(self.singles, train, residual, query)
        features = retrieval_features(self.singles, query, self.control, memory)
        positive, negative = np.split(features, 2)
        total = self.singles[query].sum(axis=1).ravel().astype("f4")
        np.testing.assert_array_equal(positive[:, 0], total)
        np.testing.assert_array_equal(negative[:, 0], -total)
        np.testing.assert_array_equal(positive[:, 4], 1)
        np.testing.assert_array_equal(negative[:, 4], -1)
        for first, baseline in [(0, "singles_tail"), (7, "unweighted")]:
            altered = memory.copy()
            altered[:, :, first:] += 100
            shifted = retrieval_features(self.singles, query, self.control, altered)
            end = FEATURES[baseline]
            np.testing.assert_array_equal(features[:, :end], shifted[:, :end])
            self.assertTrue(np.any(features[:, end:] != shifted[:, end:]))

    def test_inner_folds_leave_whole_pairs_out_of_every_memory_column(self):
        """Check the exact out-of-fold memory fed to the learner against independent split masks."""
        train = self.pairs[self.train]
        query = self.pairs[~self.train]
        y = self.effects[self.train]
        residual = y - self.singles[train].sum(axis=1)
        folds = np.random.default_rng(4551).permutation(np.arange(len(train)) % 5)
        with patch("cdse_panel.retrieval_fit.retrieval_features", wraps=retrieval_features) as features:
            _, _, threshold, _ = retrieval_fit(self.singles, self.control, train, y, query)
        self.assertAlmostEqual(threshold, np.quantile(abs(residual), .96))
        self.assertEqual(features.call_count, 2)
        memory = features.call_args_list[0].args[3]
        for fold in range(5):
            keep = folds != fold
            expected = retrieval_memory(self.singles, train[keep], residual[keep], train[~keep])
            np.testing.assert_allclose(memory[~keep], expected, atol=1e-12)
        transfer = features.call_args_list[1].args[3]
        np.testing.assert_allclose(transfer, retrieval_memory(self.singles, train, residual, query))

    def test_wessels_corroboration_cannot_enter_predictions(self):
        """Replace every second measurement and all held-out outcomes, then require identical fits."""
        data = dict(singles=self.singles, controls=self.control, parents=self.pairs, folds=self.folds,
                    pairs=np.array([f"{a}_{b}" for a, b in self.pairs]), genes=np.arange(16),
                    doubles=self.effects.copy(), support=np.full((30, 2), 30),
                    corroboration_singles=self.singles.copy(), orientation_1=self.effects.copy(),
                    orientation_2=self.effects.copy())
        data["support"][0, 0] = 29
        before = next(retrieval_splits(data, "Wessels"))
        data["doubles"][~self.train] += 1e4
        data["corroboration_singles"] += 500
        data["orientation_1"][:] = -1e4
        data["orientation_2"][:] = 1e4
        after = next(retrieval_splits(data, "Wessels"))
        self.assertEqual(len(before["pairs"]), 5)
        self.assertEqual(before["train_n"], 24)
        self.assertTrue(before["labels"].any())
        self.assertFalse(after["labels"].any())
        self.assertEqual(before["threshold"], after["threshold"])
        for field in ("scores", "signs"):
            for key, values in before[field].items():
                np.testing.assert_array_equal(after[field][key], values)

    def test_norman_reference_labels_only_enter_after_scoring(self):
        """Changing all query outcomes and evaluation cutoffs cannot move the learned threshold."""
        data = dict(singles=self.singles, controls=self.control, parents=self.pairs,
                    pairs=np.array([f"{a}+{b}" for a, b in self.pairs]), genes=np.arange(16),
                    doubles=self.effects.copy(), observed=self.effects + self.control,
                    fit=np.stack([self.folds != k for k in range(1, 6)]))
        before = next(retrieval_splits(data, "Norman"))
        data["doubles"][~self.train] = -200
        data["observed"][~self.train] = 300
        with patch("cdse_panel.retrieval_splits.LOWER", -1000), patch("cdse_panel.retrieval_splits.UPPER", 1000):
            after = next(retrieval_splits(data, "Norman"))
        self.assertTrue(before["labels"].any())
        self.assertFalse(after["labels"].any())
        self.assertEqual(before["threshold"], after["threshold"])
        for field in ("scores", "signs"):
            for key, values in before[field].items():
                np.testing.assert_array_equal(after[field][key], values)
