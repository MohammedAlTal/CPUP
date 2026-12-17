import unittest

import numpy as np
import pandas as pd

from cdse_panel.ensemble_display import MODEL_LABELS, PRIMARY_PROGRAMS
from cdse_panel.evaluate_ensemble import evaluate_ensemble


class EnsemblePairedEvaluation(unittest.TestCase):
    def test_pair_weighting_parent_removal_rank_ties_and_key_alignment(self):
        """Recover known pair errors and rank correlations from shuffled forecasts with tied ranks."""
        pairs = [("A", "B"), ("A", "C"), ("B", "D"), ("C", "D"), ("D", "E")]
        scores = np.array([[1, 5, 0, 1], [2, 4, 0, 1], [3, 3, 1, 1], [4, 2, 1, 1], [5, 1, 2, 1]])
        records = []
        for i, (a, b) in enumerate(pairs):
            for j, panel in enumerate(PRIMARY_PROGRAMS):
                y, scale = scores[i, j], j + 1
                forecasts = {name: y for name in MODEL_LABELS}
                forecasts["program_blend"] = y + i * scale
                records.append({"target_a": a, "target_b": b, "panel_id": panel, "observed_shift": y,
                                "n_cells": 30 + i * 90, "scale": scale, **forecasts})
        rows = pd.DataFrame(records)
        labels = rows[["target_a", "target_b", "panel_id", "observed_shift", "n_cells"]]
        tables = evaluate_ensemble(rows.sample(frac=1, random_state=7), labels)
        paired_key = {"model": "repeatability_blend", "comparator": "program_blend"}
        comparison = tables["paired_comparisons"].set_index(list(paired_key)).loc[tuple(paired_key.values())]
        self.assertEqual((comparison.n_pairs, comparison.n_better, comparison.n_tied), (5, 4, 1))
        self.assertEqual(comparison.mean_standardized_advantage, 2)
        sensitivity = tables["parent_sensitivity"].set_index([*paired_key, "omitted_parent"])
        leave_a = sensitivity.loc[(*paired_key.values(), "A")]
        self.assertEqual((leave_a.n_pairs_remaining, leave_a.mean_standardized_advantage), (3, 3))
        rhos = tables["program_relationships"].set_index(["program_a", "program_b", "source"])
        self.assertEqual(len(rhos), 30)
        self.assertAlmostEqual(rhos.at[(*PRIMARY_PROGRAMS[:2], "observed_shift"), "spearman_rho"], -1)
        tied = rhos.at[(PRIMARY_PROGRAMS[0], PRIMARY_PROGRAMS[2], "observed_shift"), "spearman_rho"]
        self.assertAlmostEqual(tied, np.corrcoef([1, 2, 3, 4, 5], [1.5, 1.5, 3.5, 3.5, 5])[0, 1])
        self.assertTrue(np.isnan(rhos.at[(PRIMARY_PROGRAMS[0], PRIMARY_PROGRAMS[3], "observed_shift"), "spearman_rho"]))
        with self.assertRaises(ValueError):
            evaluate_ensemble(rows, labels.iloc[1:])
        with self.assertRaises(ValueError):
            evaluate_ensemble(pd.concat([rows, rows.iloc[[0]]]), labels)
