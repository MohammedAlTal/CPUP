import unittest

import pandas as pd

from cdse_panel.program_errors.summarize_direction_sensitivity import summarize_direction_sensitivity


class CrossedErrorDirections(unittest.TestCase):
    def test_selection_and_measurement_use_disjoint_halves(self):
        """Opposite/above in A must be scored on B even when both labels change there."""
        rows = pd.DataFrame({"pair_id": ["p1", "p1", "p2"], "role": ["primary"] * 3,
                             "small_parent": [False] * 3, "large_cutoff": [1] * 3,
                             "correction_full": [0, 0, 0]})
        for half, parents, direction, miss, departure in [
            ("A", "opposite", "above", [10, 10, 10], [1, 1, 1]),
            ("B", "same", "below", [-1, 3, 8], [-2, -2, -3]),
            ("full", "same", "below", [-1, 1, 2], [-1, -1, -3]),
        ]:
            rows[f"parents_{half}"] = parents
            rows[f"direction_{half}"] = direction
            rows[f"miss_{half}"] = miss
            rows[f"departure_{half}"] = departure
        summary, events = summarize_direction_sensitivity(rows)
        crossed = summary.query("check=='crossed_cells' and select_cells=='A' and parent_direction=='opposite'").iloc[0]
        self.assertEqual((crossed.n_pairs, crossed.n_pair_programs), (2, 3))
        self.assertEqual((crossed.sign_repeated, crossed.parents_repeated), (0, 0))
        self.assertEqual(crossed.calibrated_mae, 5)
        self.assertEqual(crossed.signed_miss, 4.5)
        self.assertEqual(crossed.addition_mae, 2.5)
        self.assertEqual(events.set_index("event_direction").loc["below", "n_observed"], 1)


if __name__ == "__main__":
    unittest.main()
