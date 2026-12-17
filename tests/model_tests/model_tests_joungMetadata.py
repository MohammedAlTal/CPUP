import tempfile
import unittest
from pathlib import Path

import h5py
import pandas as pd

from cdse_panel.joung.condition_inventory import condition_inventory
from cdse_panel.joung.design_column import design_column
from cdse_panel.joung.lower_order_support import lower_order_support
from cdse_panel.joung.marker_axis import marker_axis
from cdse_panel.joung.metadata_only import metadata_only


class JoungMetadataTest(unittest.TestCase):
    def test_works_without_any_expression_data(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "metadata.h5ad"
            with h5py.File(path, "w") as h5:
                group = h5.create_group("obs/TF")
                group.create_dataset("categories", data=["A,GFP", "B,GFP", "A,B"], dtype=h5py.string_dtype())
                group.create_dataset("codes", data=[0, 1, 2])
            with h5py.File(path, "r") as h5:
                labels = design_column(h5["obs"], "TF")
        conditions = condition_inventory(pd.Series(labels))
        audit = lower_order_support(conditions, 1).iloc[0]
        self.assertTrue(audit.all_singles_supported)
        self.assertEqual(audit.no_target_reference_cells, 0)
        self.assertFalse(audit.pooled_count_support_including_reference)

    def test_metadata_reader_does_not_resolve_expression_links(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "source.h5ad"
            with h5py.File(path, "w") as h5:
                gene_axis = h5.create_group("var")
                gene_axis.create_dataset("_index", data=["A", "B"], dtype=h5py.string_dtype())
                obs = h5.create_group("obs")
                obs.create_dataset("TF", data=["A,GFP"], dtype=h5py.string_dtype())
                raw_var = h5.create_group("raw/var")
                raw_var.create_dataset("_index", data=["A", "B", "C"], dtype=h5py.string_dtype())
                h5["raw/X"] = h5py.ExternalLink("missing_raw_expression.h5", "/X")
                h5["X"] = h5py.ExternalLink("missing_expression.h5", "/X")
                obs["louvain"] = h5py.ExternalLink("missing_outcome.h5", "/cluster")
            frame, symbols, fields = metadata_only(path)
        self.assertEqual(frame.TF.tolist(), ["A,GFP"])
        self.assertEqual(symbols, {"processed": ["A", "B"], "raw": ["A", "B", "C"]})
        self.assertEqual(fields["read_annotation_fields"], ["/obs/TF", "/var/_index", "/raw/var/_index"])

    def test_triple_requires_each_constituent_pair_and_reference(self):
        conditions = condition_inventory(pd.Series(["GFP", "A,GFP", "B,GFP", "C,GFP",
                                                   "A,B", "A,C", "A,B,C"]))
        triple = lower_order_support(conditions, 1).query("n_targets == 3").iloc[0]
        self.assertEqual(triple.missing_or_low_lower_conditions, "B|C")
        self.assertFalse(triple.pooled_count_support_including_reference)
        pair = lower_order_support(conditions, 1).query("targets == 'A|B'").iloc[0]
        self.assertTrue(pair.pooled_count_support_including_reference)

    def test_marker_axis_excludes_duplicates_targets_and_missing_symbols(self):
        review = pd.DataFrame([{"program_id": "p", "eligible_markers": "A|B|C|D"}])
        row = marker_axis(review, ["A", "A", "B", "C"], {"C"}).iloc[0]
        self.assertEqual(row.matching_symbols, "B")
        self.assertEqual(row.ambiguous_symbols, "A")
        self.assertEqual(row.absent_symbols, "D")
        self.assertEqual(row.direct_external_targets, "C")
