from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from cdse_panel.random_family_features.eligible_genes import eligible_genes
from cdse_panel.random_family_features.marker_permutation import marker_permutation
from cdse_panel.random_family_features.matching_strata import matching_strata
from cdse_panel.random_family_features.parent_shifts import parent_shifts
from cdse_panel.target_holdout.iter_holdout_panels import iter_holdout_panels


ROOT = Path(__file__).resolve().parents[1]


class WholeTargetPanelFeatures(unittest.TestCase):
    def test_hidden_single_changes_only_its_own_inference_features(self):
        qc = eligible_genes(ROOT, "norman")
        ids = qc.index.to_numpy(dtype=str)
        with np.load(ROOT / "results/random_family_inputs/norman.npz", allow_pickle=False) as cache:
            targets = cache["targets"]
            full = parent_shifts(cache)[0].copy()
        held = "CEBPE"
        idx = np.flatnonzero(targets == held).item()
        altered = full.copy()
        altered[idx] = np.linspace(-80, 80, full.shape[1])
        path = "cdse_panel.target_holdout.iter_holdout_panels.parent_shifts"
        with patch(path, return_value=full[None]):
            _, actual, membership = next(iter_holdout_panels(ROOT, [held]))
        with patch(path, return_value=altered[None]):
            _, changed, rediscovered = next(iter_holdout_panels(ROOT, [held]))
        pd.testing.assert_frame_equal(membership, rediscovered, check_exact=True)
        np.testing.assert_array_equal(actual[:, targets != held], changed[:, targets != held])
        self.assertGreater(np.abs(actual[:, idx] - changed[:, idx]).max(), 1.)
        self.assertEqual(set(membership.n_discovery_singles), {104})
        self.assertEqual(len(membership), membership.stable_gene_id.nunique())
        self.assertTrue(membership.panel_size.between(4, 10).all())
        variance = full[targets != held].var(axis=0)
        selected = np.lexsort((ids, -variance))[:500]
        self.assertTrue(np.isin(membership.gene_index, selected).all())
        np.testing.assert_allclose(variance[membership.gene_index], membership.single_shift_variance, rtol=1e-14)
        strata = matching_strata(ids, qc.norman_detection_fraction.to_numpy(), np.log2(1 + qc.norman_control_cpm.to_numpy()))
        for draw in (0, 1, 499):
            donors = marker_permutation("norman", draw, strata)
            for i, (_, rows) in enumerate(membership.groupby("panel", sort=True)):
                expected = full[:, donors[rows.gene_index]].mean(axis=1)
                np.testing.assert_allclose(actual[draw, :, i], expected, atol=2e-14, rtol=1e-14)
