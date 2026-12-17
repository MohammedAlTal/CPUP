from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np
import pandas as pd


@unittest.skipUnless(all(find_spec(name) is not None for name in ("sklearn", "scipy", "threadpoolctl")),
                     "The readout needs its optional numerical dependencies.")
class FrozenEmbeddingReadout(unittest.TestCase):
    def test_synthetic_fold_isolation_and_ridge_replay(self):
        """Use synthetic coordinates to check barcode alignment, nested training and reference exclusion."""
        from cdse_panel.ensemble_display import PRIMARY_PROGRAMS
        from cdse_panel.fit_scgpt_readout import fit_scgpt_readout

        panels = list(PRIMARY_PROGRAMS)
        rng = np.random.default_rng(742)
        groups = [(f"g{i:02d}", "single", i % 5 + 1) for i in range(15)]
        groups += [("", "fit_control", 0), ("", "reference_control", 0)]
        cells = pd.DataFrame([{"barcode": f"fixture-{g}-{i}", "role": role, "target": target, "fold": fold,
                               "gemgroup": i % 2, "half": "A" if i % 4 < 2 else "B"}
                              for g, (target, role, fold) in enumerate(groups) for i in range(8)])
        x = rng.normal(size=(len(cells), 13))
        x[:, -1] = 1.
        scores = pd.DataFrame(rng.normal(size=(len(cells), 4)), columns=panels)
        inner = pd.DataFrame([{"fold": fold, "target": target, "inner_fold": i % 3 + 1}
                              for fold in range(1, 6) for i, target in enumerate(
                                  t for t, role, outer in groups if role == "single" and outer != fold)])
        order = rng.permutation(len(cells))
        fits = fit_scgpt_readout(x[order], cells.barcode.iloc[order], cells, scores, inner)
        held = 2
        evaluate = cells.fold.eq(held) | cells.role.eq("reference_control")
        train = cells.role.eq("fit_control") | (cells.role.eq("single") & cells.fold.ne(held))
        poisoned = scores.copy()
        poisoned.loc[evaluate] += rng.normal(1e4, 10., size=(evaluate.sum(), 4))
        changed = fit_scgpt_readout(x, cells.barcode, cells, poisoned, inner)
        for key in fits:
            expected = fits[key].loc[fits[key].fold.eq(held)]
            actual = changed[key].loc[changed[key].fold.eq(held)]
            pd.testing.assert_frame_equal(actual, expected, check_exact=True)

        tuning = fits["ridge_validation"].query("fold == @held")
        chosen = tuning.groupby("alpha")["validation_mse"].mean().idxmin()
        self.assertEqual(chosen, fits["outer_fits"].set_index("fold").at[held, "alpha"])
        self.assertEqual(len(tuning), 3 * 12)
        self.assertFalse(set(tuning.target) & set(cells.loc[cells.fold.eq(held), "target"]))
        z = x - x[train].mean(axis=0)
        spread = x[train].std(axis=0)
        z /= np.where(spread == 0, 1., spread)
        y = scores.to_numpy()[train]
        beta = np.linalg.solve(z[train].T @ z[train] + chosen * np.eye(x.shape[1]),
                               z[train].T @ (y - y.mean(axis=0)))
        prediction = fits["cell_predictions"].query("fold == @held").set_index("barcode")
        np.testing.assert_allclose(prediction.loc[cells.loc[evaluate, "barcode"], panels],
                                   z[evaluate] @ beta + y.mean(axis=0), atol=1e-12)
        counts = fits["cell_predictions"].groupby(["role", "barcode"]).size()
        self.assertTrue(counts.loc["single"].eq(1).all() and counts.loc["reference_control"].eq(5).all())
        with self.assertRaisesRegex(ValueError, "barcode"):
            fit_scgpt_readout(x[:-1], cells.barcode.iloc[:-1], cells, scores, inner)
        with self.assertRaisesRegex(ValueError, "Inner folds"):
            fit_scgpt_readout(x, cells.barcode, cells, scores, inner.iloc[1:])

    def test_archived_pca_replay_compares_identical_relationships(self):
        """Replay archived PCA predictions only to validate joins, summary arithmetic and figure rendering."""
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from cdse_panel.compare_scgpt_programs import compare_scgpt_programs
        from cdse_panel.plot_scgpt_readout import plot_scgpt_readout
        from cdse_panel.plot_scgpt_relationships import plot_scgpt_relationships

        directory = Path(__file__).resolve().parents[1] / "results" / "rna_pca"
        cells = pd.read_csv(directory / "cells.csv", keep_default_na=False)
        scores = pd.read_csv(directory / "ucell-scores.csv.gz")
        predictions = pd.read_csv(directory / "cell-predictions.csv.gz", keep_default_na=False)
        shifts = pd.read_csv(directory / "target-shifts.csv")
        metrics = pd.read_csv(directory / "program-metrics.csv")
        edges = pd.read_csv(directory / "program-relationships.csv")
        replay = compare_scgpt_programs(cells, scores, predictions, shifts, metrics, edges)
        self.assertEqual(len(replay["target_shifts"]), 420)
        self.assertEqual(len(replay["program_metrics"]), 8)
        self.assertEqual(len(replay["program_relationships"]), 6)
        target_table = replay["target_shifts"]
        np.testing.assert_allclose(target_table.scgpt_shift, target_table.pca_shift, rtol=0, atol=1e-11)
        relationship_table = replay["program_relationships"]
        np.testing.assert_allclose(relationship_table.scgpt_rho, relationship_table.pca_rho, rtol=0, atol=1e-11)
        for figure in (plot_scgpt_relationships(relationship_table), plot_scgpt_readout(replay["program_metrics"])):
            FigureCanvasAgg(figure).draw()
            figure.clear()
        wrong = shifts.copy()
        wrong.loc[0, "measured_shift"] += .1
        with self.assertRaisesRegex(ValueError, "measured RNA reference"):
            compare_scgpt_programs(cells, scores, predictions, wrong, metrics, edges)
