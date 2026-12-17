from importlib.util import find_spec
from itertools import combinations
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from cdse_panel.ensemble_display import PRIMARY_PROGRAMS
from cdse_panel.masked_tokens import masked_tokens
from cdse_panel.masking_contrasts import masking_contrasts
from cdse_panel.masking_design import masking_design
from cdse_panel.masking_token_audit import masking_token_audit


PCA = Path(__file__).resolve().parents[1] / "results/rna_pca"


class Masking(unittest.TestCase):
    def test_hidden_counts_and_detections_do_not_reach_tokenizer(self):
        """Changing or dropping every masked count must leave tokens and expression bins identical."""
        idx = np.arange(2431)
        ids = idx + 27
        counts = idx % 11 + 1
        excluded = (idx % 99 == 0) & (idx < 2079)
        self.assertEqual(excluded.sum(), 21)
        unmasked, _ = masked_tokens(idx, counts, "cell", ids, 0, ~np.ones(len(idx), bool))
        original = masked_tokens(idx, counts, "cell", ids, 0, excluded)
        counts[excluded] = 999999
        for view in (np.ones_like(excluded), ~excluded):
            changed = masked_tokens(idx[view], counts[view], "cell", ids, 0, excluded)
            for a, b in zip(original, changed, strict=True):
                np.testing.assert_array_equal(a, b)
        self.assertEqual(len(original[0]), 1200)
        self.assertFalse(np.isin(original[0], ids[excluded]).any())
        retained = unmasked[~np.isin(unmasked, ids[excluded])]
        self.assertLess(len(retained), 1200)
        np.testing.assert_array_equal(retained, original[0][:len(retained)])
        short = masked_tokens(idx[:100], counts[:100], "cell", ids, 0, excluded)
        self.assertEqual(len(short[0]), 99)
        self.assertEqual(short[1][0], -2)

    @unittest.skipUnless(find_spec("scipy"), "Matching requires sparse inputs.")
    def test_random_controls_are_disjoint_and_use_only_fit_cells(self):
        """Perturb all non-fitting cells and check that the masks remain unchanged."""
        from scipy.sparse import csr_matrix

        markers = pd.read_csv(PCA / "marker-coverage.csv").marker.tolist()
        symbols = markers + [f"control{i}" for i in range(150)] + ["target"]
        genes = pd.DataFrame({"symbol": symbols, "vocab_id": np.arange(len(symbols))})
        cells = pd.DataFrame({"role": ["fit_control"] * 500 + ["single", "reference_control"],
                              "target": [""] * 500 + ["target", ""]})
        counts = np.random.default_rng(3).poisson(2, size=(len(cells), len(genes)))
        inputs = {"cells": cells, "genes": genes, "counts": csr_matrix(counts)}
        masks, matches = masking_design(inputs, PCA)
        self.assertEqual(masks["markers"], markers)
        self.assertEqual(matches.matched_gene.nunique(), 63)
        self.assertFalse(set(matches.matched_gene).intersection([*markers, "target"]))
        counts[500:] += 10000
        inputs["counts"] = csr_matrix(counts)
        new, other = masking_design(inputs, PCA)
        self.assertEqual(new, masks)
        pd.testing.assert_frame_equal(matches, other)
        counts = np.ones((2, len(genes)), dtype=int)
        inputs["counts"] = csr_matrix(counts)
        full = np.full((2, 1199), -1)
        full[:, :len(genes)] = genes.vocab_id
        hidden = np.full_like(full, -1)
        hidden[:, :len(genes) - 21] = genes.vocab_id[21:]
        checked = masking_token_audit(inputs, full, hidden, markers, markers)
        self.assertEqual(checked["mean_removed_from_slots"], 21)
        self.assertEqual(checked["mean_replacement_genes"], 0)
        hidden[0, [3, 4]] = hidden[0, [4, 3]]
        with self.assertRaises(ValueError):
            masking_token_audit(inputs, full, hidden, markers, markers)

    def test_paired_rank_contrasts_and_rna_identity(self):
        """Compare the bootstrap point contrasts with direct arithmetic on held-out pilot shifts."""
        pilot = pd.read_csv(PCA / "target-shifts.csv")
        copies = []
        for method in ("pca", "scgpt"):
            for mask in ("unmasked", "markers", "random_01", "random_02", "random_03"):
                use_pred = mask in {"markers", "random_01"}
                shift = pilot.pca_shift if use_pred else pilot.measured_shift
                copies.append(pilot.assign(model=method, mask=mask, predicted_shift=shift))
        frame = pd.concat(copies, ignore_index=True)
        contrasts = masking_contrasts(frame, draws=35)
        scores = contrasts.query("model == 'pca' and contrast == 'markers_minus_random'")
        edge = scores.loc[scores.metric.eq("absolute_edge_gap")]
        estimates = pd.read_csv(PCA / "program-relationships.csv").rho_difference.abs().to_numpy()
        self.assertEqual(list(zip(edge.program_a, edge.program_b))[:-1], list(combinations(PRIMARY_PROGRAMS, 2)))
        np.testing.assert_allclose(edge.estimate, np.r_[estimates, estimates.mean()] * 2/3, atol=1e-12)
        self.assertTrue((edge.lower_95 >= -1e-14).all())
        self.assertTrue((edge.upper_95 >= edge.lower_95).all())
        frame.loc[0, "measured_shift"] += 1
        with self.assertRaises(ValueError):
            masking_contrasts(frame, draws=2)
