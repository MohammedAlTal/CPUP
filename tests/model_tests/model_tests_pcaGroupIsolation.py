from importlib.util import find_spec
import unittest

import numpy as np
import pandas as pd


@unittest.skipUnless(all(find_spec(name) is not None for name in ("scipy", "sklearn", "threadpoolctl")),
                     "The RNA–PCA pilot requires its optional numerical dependencies.")
class PcaGroupIsolation(unittest.TestCase):
    def test_outer_groups_references_and_training_only_projection(self):
        """Compare a held-out fold with dense regression and change its observed labels to test isolation."""
        from scipy.sparse import csr_matrix
        from cdse_panel.ensemble_display import PRIMARY_PROGRAMS
        from cdse_panel.fit_pca_pilot import fit_pca_pilot
        from cdse_panel.summarize_pca_pilot import summarize_pca_pilot

        rng = np.random.default_rng(135)
        panels = list(PRIMARY_PROGRAMS)
        groups = [(f"g{i:02d}", "single", i % 5 + 1) for i in range(10)]
        groups += [("", "fit_control", 0), ("", "reference_control", 0)]
        cells = pd.DataFrame([
            {"barcode": f"cell-{group}-{cell}", "target": target, "role": role, "fold": fold,
             "gemgroup": cell % 2 + 1, "half": "A" if cell % 4 < 2 else "B"}
            for group, (target, role, fold) in enumerate(groups) for cell in range(8)
        ])
        counts = rng.integers(0, 25, size=(len(cells), 16))
        expression = csr_matrix(counts)
        truth = pd.DataFrame(rng.uniform(size=(len(cells), len(panels))), columns=panels)
        fit = fit_pca_pilot(expression, cells, truth, n_components=3)
        self.assertEqual(len(fit["outer_fits"]), 5)
        self.assertEqual(len(fit["inner_fits"]), 15)
        fold = 3
        training = ((cells.role.eq("single") & cells.fold.ne(fold)) | cells.role.eq("fit_control")).to_numpy()
        heldout = (cells.fold.eq(fold) | cells.role.eq("reference_control")).to_numpy()
        shifted = truth.copy()
        shifted.loc[heldout] += 100
        changed = fit_pca_pilot(expression, cells, shifted, n_components=3)
        for name in ("cell_predictions", "outer_fits", "inner_fits", "ridge_validation", "readout_parameters"):
            expected = fit[name].loc[fit[name].fold.eq(fold)]
            actual = changed[name].loc[changed[name].fold.eq(fold)]
            pd.testing.assert_frame_equal(expected, actual, check_exact=True)

        x = np.log1p(10_000 * counts / counts.sum(axis=1, keepdims=True))
        center = x[training].mean(axis=0)
        _, _, axes = np.linalg.svd(x[training] - center, full_matrices=False)
        coordinates = (x - center) @ axes[:3].T
        z = (coordinates - coordinates[training].mean(axis=0)) / coordinates[training].std(axis=0)
        alpha = fit["outer_fits"].set_index("fold").at[fold, "alpha"]
        train_y = truth.loc[training].to_numpy()
        coef = np.linalg.solve(z[training].T @ z[training] + alpha * np.eye(3),
                               z[training].T @ (train_y - train_y.mean(axis=0)))
        pred = fit["cell_predictions"].loc[fit["cell_predictions"].fold.eq(fold)].set_index("barcode")
        np.testing.assert_allclose(pred.loc[cells.loc[heldout, "barcode"], panels],
                                   z[heldout] @ coef + train_y.mean(axis=0), atol=1e-11)
        result = summarize_pca_pilot(cells, truth, fit["cell_predictions"])
        self.assertEqual(len(result["target_shifts"]), 40)
        self.assertEqual(len(result["program_relationships"]), 6)
        observed = result["target_shifts"].set_index(["target", "panel_id"]).at[("g02", panels[0]), "measured_shift"]
        independently = truth.loc[cells.target.eq("g02"), panels[0]].mean() - truth.loc[
            cells.role.eq("reference_control"), panels[0]].mean()
        self.assertAlmostEqual(observed, independently)
