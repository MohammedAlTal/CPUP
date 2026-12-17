"""Check the eligibility boundary and prevent outcome metrics from changing candidate selection."""
import csv
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from cdse_panel.shared_programs.candidate_definitions import candidate_definitions
from cdse_panel.shared_programs.gene_decision import gene_decision
from cdse_panel.shared_programs.panel_overlap import panel_overlap


class SharedManualDefinitions(unittest.TestCase):
    def test_upstream_response_and_usability_have_no_gate(self):
        fields = ["dataset", "family", "program", "genes", "n_genes", "source", "flagged_poor_fit", "max_abs_z", "usable"]
        common = {"family": "A_manual", "program": "fixture", "n_genes": "5", "source": "test", "flagged_poor_fit": ""}
        rows = [{**common, "dataset": "norman", "genes": "A;B;C;D;E"},
                {**common, "dataset": "wessels", "genes": "A;B;C;D;F"}]
        with TemporaryDirectory() as temp:
            path = Path(temp) / "source.csv"
            results = []
            for flag, response in ((True, 99), (False, -99)):
                with path.open("w") as stream:
                    writer = csv.DictWriter(stream, fieldnames=fields)
                    writer.writeheader()
                    writer.writerows([{**r, "max_abs_z": response, "usable": flag} for r in rows])
                results.append(candidate_definitions(path))
        self.assertEqual(results[0], results[1])
        self.assertEqual(results[0][0]["shared_markers"], "A|B|C|D")

    def test_equal_threshold_in_either_screen_and_one_sided_target(self):
        q = {"gene": "A", "is_screen_target": False, "is_unique_endogenous": True,
             "control_detection_fraction": .05, "control_cpm": 1}
        self.assertEqual(gene_decision({"norman": q, "wessels": q}), "")
        self.assertIn("wessels:direct_target", gene_decision({"norman": q, "wessels": {**q, "is_screen_target": True}}))
        self.assertIn("norman:detection_below_5pct", gene_decision({"norman": {**q, "control_detection_fraction": .049}, "wessels": q}))
        self.assertIn("norman:cpm_below_1", gene_decision({"norman": {**q, "control_cpm": .99}, "wessels": q}))
        ambiguous = {**q, "is_unique_endogenous": False, "control_cpm": "", "control_detection_fraction": ""}
        self.assertEqual(gene_decision({"norman": q, "wessels": ambiguous}), "wessels:feature_unavailable_or_ambiguous")

    def test_shared_markers_can_make_a_disjoint_network_edge_unscorable(self):
        a = {"program_id": "small", "eligible_markers": "A|B|C|D", "eligible_for_scoring": True}
        b = {"program_id": "large", "eligible_markers": "A|E|F|G|H", "eligible_for_scoring": True}
        pair, = panel_overlap([a,b])
        self.assertTrue(pair["eligible_pair"])
        self.assertFalse(pair["disjoint_marker_test_available"])
        self.assertEqual(pair["n_a_only"], 3)
