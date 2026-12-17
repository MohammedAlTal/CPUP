from importlib.util import find_spec
import unittest

import numpy as np
import pandas as pd


@unittest.skipUnless(all(find_spec(name) for name in ("scipy", "sklearn", "threadpoolctl")),
                     "The masked PCA comparison requires the optional numerical dependencies.")
class MaskedPca(unittest.TestCase):
    def test_removed_counts_cannot_affect_projection_or_library_denominator(self):
        """Compare masked fits with a retained-only baseline after perturbing every excluded count."""
        from scipy.sparse import csr_matrix
        from cdse_panel.ensemble_display import PRIMARY_PROGRAMS
        from cdse_panel.fit_pca_pilot import fit_pca_pilot
        from cdse_panel.masked_pca import masked_pca

        rng = np.random.default_rng(137)
        groups = [(f"t{i}", "single", i % 5 + 1) for i in range(10)]
        groups += [("", "fit_control", 0), ("", "reference_control", 0)]
        cells = pd.DataFrame([
            {"barcode": f"{group}-{cell}", "target": target, "role": role, "fold": fold,
             "gemgroup": cell % 2 + 1, "half": "A" if cell < 4 else "B"}
            for group, (target, role, fold) in enumerate(groups) for cell in range(8)
        ])
        genes = pd.DataFrame({"symbol": [f"gene{i}" for i in range(63)]})
        excluded = genes.index.to_numpy() % 3 == 1
        mask = genes.loc[excluded, "symbol"].tolist()
        counts = rng.integers(0, 8, (len(cells), len(genes)))
        scores = pd.DataFrame(rng.random((len(cells), 4)), columns=PRIMARY_PROGRAMS)
        expected = fit_pca_pilot(csr_matrix(counts[:, ~excluded]), cells, scores)
        inputs = {"genes": genes, "cells": cells, "scores": scores, "counts": csr_matrix(counts),
                  "inner_folds": expected["inner_target_folds"]}
        original = masked_pca(inputs, mask)
        counts[:, excluded] += rng.integers(1, 100000, (len(cells), len(mask)))
        inputs["counts"] = csr_matrix(counts)
        changed = masked_pca(inputs, mask[::-1])
        for name in expected:
            pd.testing.assert_frame_equal(expected[name], original[name], check_exact=True)
            pd.testing.assert_frame_equal(expected[name], changed[name], check_exact=True)
        for invalid in (mask[:20], mask[:20] + mask[:1], mask[:20] + ["unknown"]):
            with self.assertRaisesRegex(ValueError, "21 distinct"):
                masked_pca(inputs, invalid)
        inputs["inner_folds"] = inputs["inner_folds"].iloc[:-1]
        with self.assertRaisesRegex(ValueError, "archived inner"):
            masked_pca(inputs, [])
