import unittest

import numpy as np
import pandas as pd

from cdse_panel.program_repeatability.candidate_checks import candidate_checks
from cdse_panel.program_repeatability.half_directions import half_directions
from cdse_panel.program_repeatability.program_ranks import program_ranks
from cdse_panel.program_repeatability.reciprocal_discovery import reciprocal_discovery
from cdse_panel.program_repeatability.review_inputs import CUTOFFS, RESIDUALS


class ProgramRepeatabilityRanking(unittest.TestCase):
    def test_eight_strict_margins_and_cutoff_isolation(self):
        rows = []
        for half in ["A", "B"]:
            for fold in range(1, 6):
                values = [-fold] * 4
                if half == "B" and fold == 5:
                    values[0] = -4
                rows.append({"pair_id": f"P{fold}", "program_id": "one", "development_fold": fold,
                             "half": half, "seed": 4480, "negative_log_markers": 0, "negative_linear_markers": 0,
                             **dict(zip(RESIDUALS, values))})
        halves = pd.DataFrame(rows)
        cutoff = halves[["program_id", "development_fold"]].drop_duplicates().assign(**dict.fromkeys(CUTOFFS, 4))
        labeled, learned = half_directions(halves, cutoff)
        candidate = pd.DataFrame([dict(program_id="one", pair_id="P5", development_fold=5, direction="below",
                                       endpoint_label="RNA", rank=1)])
        result, _ = candidate_checks(labeled, candidate)
        r = result.iloc[0]
        self.assertTrue(r.sign_agreement)
        self.assertFalse(r.confirmed)
        self.assertEqual(r.n_halves_passing, 1)
        self.assertEqual(r.B_min_ratio, 1)
        self.assertTrue(r.half_cutoff_confirmed)
        # Change every held answer and verify that neither half's training threshold moves.
        corrupted = halves.copy()
        corrupted.loc[corrupted.development_fold.eq(5), RESIDUALS] = 100
        _, changed = half_directions(corrupted, cutoff)
        pd.testing.assert_frame_equal(learned.query("development_fold == 5"), changed.query("development_fold == 5"))
        self.assertAlmostEqual(learned.query("development_fold == 5").iloc[0]["half_" + CUTOFFS[0]], 3.7)

    def test_reciprocal_denominators_include_all_pair_programs(self):
        a = ["above", "above", "below", "ordinary", "ordinary"]
        b = ["above", "below", "ordinary", "below", "below"]
        rows = pd.DataFrame({"pair_id": ["P1", "P2", "P3", "P4", "P5"] * 2, "program_id": "one",
                             "development_fold": list(range(1, 6)) * 2, "seed": 4480,
                             "half": ["A"] * 5 + ["B"] * 5, "half_direction": a + b})
        table = reciprocal_discovery(rows).set_index(["discovery_half", "direction"])
        self.assertEqual(table.loc[("A", "all"), "eligible"], 5)
        self.assertEqual(table.loc[("A", "all"), "discoveries"], 3)
        self.assertEqual(table.loc[("B", "all"), "discoveries"], 4)
        self.assertEqual(table.loc[("A", "all"), "confirmed"], 1)
        self.assertEqual(table.loc[("B", "all"), "other_half_strict_opposite"], 1)

    def test_zeros_and_tied_ranks(self):
        programs = pd.DataFrame({"program_id": ["c", "b", "a"], "endpoint_label": ["C", "B", "A"]})
        decisions = pd.DataFrame({"program_id": ["a", "b"], "direction": ["above", "below"],
                                  "confirmed": True, "n_halves_passing": 2, "half_cutoff_confirmed": True,
                                  "sign_agreement": True, "stable_8_of_10": True,
                                  "confirmed_and_stable_8_of_10": True, "weakest_ratio": [1.2, 1.1]})
        splits = decisions.assign(seed=4480)
        scored = programs.assign(seed=4480, pair_id="x")
        ranks, counts = program_ranks(programs, decisions, splits, scored)
        self.assertEqual(ranks.program_id.tolist(), ["a", "b", "c"])
        self.assertEqual(ranks["rank"].tolist(), [1, 1, 3])
        self.assertTrue(np.isnan(ranks.iloc[2].retention))
        self.assertEqual(counts.query("program_id == 'c'").confirmed.item(), 0)


if __name__ == "__main__":
    unittest.main()
