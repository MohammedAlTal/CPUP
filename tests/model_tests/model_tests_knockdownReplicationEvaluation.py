import unittest

import pandas as pd

from cdse_panel.knockdown_replication.comparative_links import comparative_links
from cdse_panel.knockdown_replication.comparative_ranks import comparative_ranks
from cdse_panel.program_repeatability.review_inputs import RESIDUALS


class KnockdownReplicationEvaluation(unittest.TestCase):
    def test_leave_fold_out_strict_cutoffs_and_zero_rank(self):
        full_rows = []
        for program in ["first", "second"]:
            for index, value in enumerate([.5, -.6, .4, .5, .6, 1., .5, .55, 10., -10.]):
                if program == "second":
                    value = 1.
                full_rows.append({"program_id": program, "pair_id": f"p{index}", "development_fold": 1 + index//2,
                                  **dict.fromkeys(RESIDUALS, value)})
        full = pd.DataFrame(full_rows)
        a, b = full.copy().assign(half="A"), full.copy().assign(half="B")
        b.loc[b.pair_id.eq("p9"), RESIDUALS[0]] = 10.
        anchor = pd.concat([a,b], ignore_index=True)
        halves = pd.concat([anchor.assign(seed=seed) for seed in range(4500,4510)])
        order = pd.concat([anchor.assign(assignment=x, seed=4500) for x in ["primary", "swapped"]])
        norman = pd.DataFrame({"program_id": ["first", "second"], "endpoint_label": ["First", "Second"]})
        for name in ["rank", "eligible_pairs", "candidates", "confirmed", "confirmed_above", "confirmed_below", "prevalence"]:
            norman[name] = 0
        ranks, events, cut = comparative_ranks(full, halves, order, norman)
        primary = ranks.set_index("program_id").loc["first"]
        self.assertEqual((primary.wessels_candidates, primary.wessels_confirmed, primary.wessels_stable_8_of_10), (2,1,1))
        self.assertEqual(ranks.set_index("program_id").loc["second", "wessels_rank"], 2)
        self.assertEqual((cut.query("development_fold == 5").n_train_pairs == 8).sum(), 2)
        self.assertFalse(events.set_index(["program_id","pair_id"]).loc[("first","p9"), "confirmed"])

    def test_signed_crosses_and_split_recurrence(self):
        rows = []
        for seed in range(4500,4510):
            for half in ["A","B"]:
                for i in range(8):
                    for program, sign in [("a",1),("b",-1),("c",1 if seed < 4507 else -1)]:
                        rows.append({"seed": seed, "half": half, "pair_id": f"p{i}", "program_id": program,
                                     **dict.fromkeys(RESIDUALS, i*sign)})
        halves = pd.DataFrame(rows)
        orders = pd.concat([halves.query("seed == 4500").assign(assignment=key) for key in ["primary", "swapped"]])
        links = pd.DataFrame({"program_a": ["a", "a"], "program_b": ["b","c"], "sign": ["negative","positive"],
                              "weight": [.51,.48], "n_repeated_splits": [9,10]})
        comparisons, _, _ = comparative_links(halves, orders, links)
        rows = comparisons.set_index("program_b")
        self.assertTrue(rows.loc["b","wessels_repeated"])
        self.assertAlmostEqual(rows.loc["b","wessels_min_aligned_rho"], 1.)
        self.assertEqual(rows.loc["c","wessels_status"], "insufficient_split_recurrence")
        self.assertEqual(rows.loc["c","wessels_supporting_splits"], 7)
        self.assertTrue(rows.loc["c","order_repeated"])
