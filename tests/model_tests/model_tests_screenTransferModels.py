import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from cdse_panel.family_models.feature_block import feature_block
from cdse_panel.fit_ridge_fold import fit_ridge_fold
from cdse_panel.screen_transfer_models.fit_transfer import fit_transfer
from cdse_panel.screen_transfer_models.source_parameters import source_parameters
from cdse_panel.screen_transfer_models.target_identities import target_identities

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
DESTINATION_REGISTER = ("targets", "target_a", "target_b", "pair_ids", "folds", "programs",
                        "centers", "full_single", "half_double_cells", "seeds")


class ScreenTransferModels(unittest.TestCase):
    def test_no_hidden_destination_archive_values_needed(self):
        for source, destination in (("norman", "wessels"), ("wessels", "norman")):
            with self.subTest(source=source), TemporaryDirectory() as tmp:
                root = Path(tmp)
                small = root / "results/cross_panel_inputs"
                small.mkdir(parents=True)
                (root / "results/rotation_inputs").symlink_to(RESULTS / "rotation_inputs", target_is_directory=True)
                for name in (f"{source}.npz", "marker-design.csv"):
                    (small / name).symlink_to(RESULTS / "cross_panel_inputs" / name)
                path = Path(f"{destination}.npz")
                with np.load(RESULTS / "cross_panel_inputs" / path, allow_pickle=False) as data:
                    np.savez(small / path, **{key: data[key] for key in DESTINATION_REGISTER})
                output = root / "fit"
                fit_transfer(root, source, destination, output)
                self.assertEqual(len(list(output.iterdir())), 4)
                for file in output.iterdir():
                    self.assertEqual(file.read_bytes(), (RESULTS / "screen_transfer_models" / file.name).read_bytes())

    def test_source_oof_replays_within_screen_folds(self):
        keys = ["assay", "input_half", "truth_half", "pair_id", "development_fold", "panel_id"]
        for s, d in (("norman", "wessels"), ("wessels", "norman")):
            new = pd.read_csv(RESULTS / "screen_transfer_models" / f"{s}-to-{d}-source-oof.csv.gz").set_index(keys)
            old = pd.read_csv(RESULTS / "rotation_models" / f"{s}-predictions.csv.gz", usecols=keys + ["ridge"])
            self.assertTrue(new.index.is_unique)
            self.assertTrue(old.set_index(keys).index.is_unique)
            np.testing.assert_array_equal(new.ridge, old.set_index(keys).reindex(new.index).ridge)

    def test_stable_ids_disjoint_across_screens(self):
        ids = target_identities(ROOT)
        self.assertEqual(ids.groupby("screen").stable_gene_id.nunique().to_dict(), {"norman": 105, "wessels": 26})
        self.assertTrue(ids.stable_gene_id.is_unique)

    def test_source_fit_and_half_penalty_match_scalar_reference(self):
        rng = np.random.default_rng(1026)
        folds = np.tile(np.arange(1, 6), 5)
        base = rng.normal(size=(21, len(folds), 4, 3))
        extra = rng.normal(size=(21, len(folds), 8))
        extra[:, :, -2:] = extra[0, :, -2:]
        x = feature_block(base, extra)
        y = rng.normal(size=(len(folds), 4))
        residual = y - base[0, :, :, 0]
        params, calibrated, weights, source_oof = source_parameters(base, extra, y, folds)
        q = np.zeros_like(y)
        delta = np.zeros((10, *q.shape))
        for p in range(y.shape[1]):
            features = list(map(str, range(x.shape[-1])))
            for fold in range(1, 6):
                held = folds == fold
                qheld, _ = fit_ridge_fold(x[0, ~held, p], residual[~held, p],
                                          x[:, held, p].reshape(-1, len(features)), feature_names=features)
                views = qheld.reshape(len(x), held.sum())
                q[held, p] = views[0]
                delta[:, held, p] = views[1::2] - views[2::2]
            for fitted, names in ((params, features), (calibrated, ["0"])):
                design = x[0, :, p, :len(names)]
                _, reference = fit_ridge_fold(design, residual[:, p], design, feature_names=names)
                np.testing.assert_allclose(fitted[2][p], reference["intercept"])
                for coef, tag in ((0, "train_mean"), (1, "train_divisor"), (3, "coefficient")):
                    np.testing.assert_allclose(fitted[coef][p], [reference[f"{tag}_{n}"] for n in names], atol=1e-13)
        np.testing.assert_allclose(source_oof, base[0, :, :, 0] + q, atol=1e-13)
        deltabase = base[1::2, :, :, 0] - base[2::2, :, :, 0]
        qr, qq = (q * residual).sum(axis=0), (q * q).sum(axis=0)
        weight = np.clip(qr.sum() / qq.sum(), 0, 1)
        tau = 10 * qq.sum() / (q.size)
        cross = (delta * deltabase).mean(axis=0).sum(axis=0)
        spread = (delta ** 2).mean(axis=0).sum(axis=0)
        expected = np.clip((qr + tau * weight - .25 * cross) / (qq + tau + .25 * spread), 0, 1)
        np.testing.assert_allclose(weights.repeatability_weight, expected, atol=1e-13)
