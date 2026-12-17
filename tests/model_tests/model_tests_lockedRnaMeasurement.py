from pathlib import Path
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from cdse_panel.measure_locked_doubles import measure_locked_doubles
from cdse_panel.pair_measurement_tables import pair_measurement_tables


class LockedRNAMeasurement(unittest.TestCase):
    def test_freeze_gate_and_lane_weighted_test_references(self):
        """Reject an absent freeze, then verify T-reference arithmetic with synthetic lane totals."""
        with patch("cdse_panel.measure_pair_partition.download_norman_files") as raw:
            with self.assertRaisesRegex(ValueError, "frozen forecasts"):
                measure_locked_doubles(Path("raw"), Path("split"), Path("panel"), None)
            raw.assert_not_called()
        lanes = pd.DataFrame([
            ["T_control", "", "", 1, 3, 100, 2, 0],
            ["T_control", "", "", 2, 1, 150, 9, 6],
            ["test", "A", "B", 1, 1, 100, 3, 4],
            ["test", "A", "B", 2, 3, 300, 9, 12],
        ], columns=["condition_role", "target_a", "target_b", "gemgroup", "n_cells", "library_umis", "X", "Y"])
        pairs = pd.DataFrame([["A", "B", 4]], columns=["target_a", "target_b", "n_cells"])
        panels = [{"id": "example", "markers": ["X", "Y"]}]
        tables = pair_measurement_tables(lanes, pairs, panels, "test")
        effects = tables["test_marker_effects"]
        np.testing.assert_allclose(effects["treated_cpm"], [30_000, 40_000])
        np.testing.assert_allclose(effects["control_cpm"], [50_000, 30_000])
        shifts = np.log2([30_000.05, 40_000.05]) - np.log2([50_000.05, 30_000.05])
        np.testing.assert_allclose(effects["log2_shift"], shifts)
        self.assertAlmostEqual(tables["test_labels"]["observed_shift"].item(), shifts.mean())
        with self.assertRaisesRegex(ValueError, "assigned reference"):
            pair_measurement_tables(lanes.replace({"T_control": "D_control"}), pairs, panels, "test")
        with self.assertRaisesRegex(ValueError, "contributing lane"):
            pair_measurement_tables(lanes.drop(index=1), pairs, panels, "test")
