from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import h5py
import numpy as np
import pandas as pd

from cdse_panel.shared_programs.control_gene_qc import control_gene_qc
from cdse_panel.shared_programs.selected_marker_counts import selected_marker_counts
from cdse_panel.shared_programs.verify_shared_measurements import verify_shared_measurements


class SharedScoreMatrices(unittest.TestCase):
    def test_row_selection_endogenous_denominator_and_control_only_gate(self):
        # An invalid value on the excluded row would fail validation if it were read.
        cells = pd.DataFrame({"barcode": ["C", "A"], "condition_role": ["S_control", "single"],
                              "condition": ["S", "TF"], "gemgroup": [1, 1]}, index=[0, 2])
        genes = pd.DataFrame({"feature_id": ["e1", "e2", "e3", "e4"], "gene": ["x", "y", "y", "bg"]})
        with TemporaryDirectory() as directory, h5py.File(Path(directory)/"counts.h5", "w") as h:
            matrix = h.create_group("X")
            matrix.attrs["shape"] = [3, 5]
            matrix.attrs["encoding-type"] = "csr_matrix"
            matrix["indptr"] = [0, 3, 4, 7]
            matrix["indices"] = [0, 3, 4, 0, 0, 3, 4]
            matrix["data"] = [1, 9, 900, -1, 5, 15, 200]
            ordered, counts, mapped, _ = selected_marker_counts(matrix, cells, genes, {"x", "y", "z"})
            self.assertEqual(ordered.barcode.tolist(), ["A", "C"])
            self.assertEqual(ordered.library_umis.tolist(), [20, 10])
            self.assertEqual(counts.toarray().tolist(), [[5], [1]])
            qc = control_gene_qc("screen", ordered, genes, mapped, counts, {"x", "y", "z"}, {"z"}).set_index("gene")
            self.assertEqual(qc.at["x", "control_cpm"], 100000)
            self.assertEqual(qc.at["x", "control_detection_fraction"], 1)
            self.assertFalse(qc.at["y", "is_unique_endogenous"])
            self.assertEqual(qc.at["y", "feature_ids"], "e2|e3")
            self.assertTrue(np.isnan(qc.at["z", "control_cpm"]))
            self.assertTrue(qc.at["z", "is_screen_target"])
            with self.assertRaisesRegex(ValueError, "frozen singles"):
                selected_marker_counts(matrix, cells.assign(condition_role="double"), genes, {"x"})

    def test_committed_scores_and_split_ranks(self):
        evidence = verify_shared_measurements(Path(__file__).resolve().parents[1])
        self.assertEqual(evidence.scores_recomputed.to_dict(), {"norman": 3990, "wessels": 988})
        self.assertEqual(evidence.split_half_rows_verified.to_dict(), {"norman": 39900, "wessels": 9880})
