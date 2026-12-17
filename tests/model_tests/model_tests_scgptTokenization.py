from hashlib import sha256
from importlib.util import find_spec
import unittest

import numpy as np


@unittest.skipUnless(find_spec("torch"), "Frozen scGPT uses the optional PyTorch dependency.")
class ScgptTokenization(unittest.TestCase):
    def test_agrees_with_pinned_scgpt_collator_for_ties_and_truncation(self):
        """Compare short and overlength rows against independently generated upstream fixtures."""
        from cdse_panel.scgpt_cell_tokens import scgpt_cell_tokens

        # Generated from the pinned upstream DataCollator with the two barcode-derived seeds.
        references = {
            8: "ee34ddf529eff084878b6c0fb9d1d78aa0d5408448b7c44d6fb513ed1d1db207",
            1250: "de2e9c26d49cf1669b036f4951adbfff42658bbe0068c23bda901b7bba287bef",
        }
        for length, expected in references.items():
            with self.subTest(length=length):
                gene_ids = 30 + np.arange(length, dtype=np.int64)
                counts = np.resize(np.array([1, 1, 1, 2, 4, 4, 9]), length)
                tokens, values = scgpt_cell_tokens(gene_ids, counts, 18, "fixture", 4486)
                payload = tokens.astype("<i8").tobytes() + values.astype("<f4").tobytes()
                self.assertEqual(sha256(payload).hexdigest(), expected)
