import unittest

import numpy as np
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from threadpoolctl import threadpool_limits

from cdse_panel.ensemble_parent_features import ensemble_parent_features
from cdse_panel.target_holdout.predict_ridge_scope import predict_ridge_scope


class WholeTargetRidge(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(81)
        self.anchors = rng.normal(size=(15, 32))
        self.panels = rng.normal(size=(2, 15, 7))
        train_pairs = [(a, b) for a in range(1, 10) for b in range(a + 1, 11)][:34]
        self.train = np.r_[np.ones(len(train_pairs), bool), [False] * 3]
        self.parents = tuple(np.asarray(train_pairs + [(0, 1), (0, 7), (7, 12)]).T)
        self.outcomes = rng.normal(size=(len(train_pairs), 32))
        self.scale = np.maximum(.05, np.sqrt((self.anchors[1:] ** 2).mean(axis=0)))

    def test_matches_independent_ridge_for_every_program_and_assignment(self):
        train = self.train
        pa, pb = self.parents
        training_parents = np.unique(np.r_[pa[train], pb[train]])
        base = self.anchors / self.scale
        anchor_features = ensemble_parent_features(base[pa], base[pb])
        with threadpool_limits(limits=1):
            pred, core, add = predict_ridge_scope(self.anchors, self.panels, self.parents, train,
                                                   ~train, self.outcomes, self.scale)
            for draw, panels in enumerate(self.panels):
                fit = panels[training_parents]
                z = (panels - fit.mean(axis=0)) / fit.std(axis=0)
                pca = PCA(n_components=3, svd_solver="full").fit(z[training_parents])
                pc = pca.transform(z) * (np.sqrt(len(fit)) / pca.singular_values_)
                extra = ensemble_parent_features(pc[pa], pc[pb]).reshape(len(train), 9)
                for k in range(32):
                    design = np.c_[anchor_features[:, k], extra]
                    x = (design - design[train].mean(axis=0)) / design[train].std(axis=0)
                    residual = self.outcomes[:, k] / self.scale[k] - anchor_features[train, k, 0]
                    model = Ridge(alpha=.1 * train.sum(), solver="cholesky").fit(x[train], residual)
                    expected = model.predict(x[~train])*self.scale[k] + add[:, k]
                    np.testing.assert_allclose(pred[draw, :, k], expected, atol=1e-11, rtol=1e-11)
            np.testing.assert_allclose(add, self.anchors[pa[~train]] + self.anchors[pb[~train]])
            self.assertEqual(core.shape, add.shape)

    def test_held_single_only_changes_predictions_that_use_it(self):
        mask, panels, anchors = self.train, self.panels.copy(), self.anchors.copy()
        p1, c1, a1 = predict_ridge_scope(anchors, panels, self.parents, mask, ~mask, self.outcomes, self.scale)
        panels[:, 0] += 77
        anchors[0] -= 45
        p2, c2, a2 = predict_ridge_scope(anchors, panels, self.parents, mask, ~mask, self.outcomes, self.scale)
        for x, y in [(p1[:, -1], p2[:, -1]), (c1[-1], c2[-1]), (a1[-1], a2[-1])]:
            np.testing.assert_allclose(x, y, atol=1e-12, rtol=0)
        self.assertGreater(np.max(np.abs(p1[:, 0] - p2[:, 0])), 1.)
