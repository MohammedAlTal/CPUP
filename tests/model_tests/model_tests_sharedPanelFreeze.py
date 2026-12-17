import hashlib
import json
import unittest
from pathlib import Path

import numpy as np
import pandas as pd


class SharedPanelFreeze(unittest.TestCase):
    def test_release_matches_registered_membership_and_control_evidence(self):
        """Check the frozen definitions and complex V decision without reading perturbation outcomes."""
        root = Path(__file__).resolve().parents[1]
        release = root / "results/shared_panel_freeze"
        manifest = json.loads((release / "manifest.json").read_bytes())
        for paths, directory in [(manifest["output_sha256"], release), (manifest["input_sha256"], root)]:
            for name, digest in paths.items():
                with self.subTest(file=name):
                    self.assertEqual(hashlib.sha256((directory / name).read_bytes()).hexdigest(), digest)
        original = pd.read_csv(root / "results/shared_program_definitions/panel-review.csv")
        endpoints = pd.read_csv(release / "endpoints.csv").set_index("program_id", verify_integrity=True)
        markers = pd.read_csv(release / "markers.csv")
        self.assertEqual(set(endpoints.source_program), set(original.program_id))
        flags = original.loc[original.eligible_for_scoring & original.curation_priority.eq("priority")]
        self.assertEqual(len(flags), 19)
        self.assertTrue(endpoints.freeze_reason.str.strip().str.len().gt(0).all())
        passes = endpoints.loc[endpoints.role.isin(["primary", "sensitivity"])]
        self.assertEqual(set(markers.program_id), set(passes.index))
        self.assertFalse(markers.duplicated(["program_id", "stable_gene_id"]).any())
        self.assertTrue(markers.stable_gene_id.str.fullmatch(r"ENSG\d{11}").all())
        sizes = markers.groupby("program_id").size()
        np.testing.assert_array_equal(sizes, passes.loc[sizes.index, "marker_count"])
        self.assertTrue(sizes.ge(4).all())
        np.testing.assert_allclose(markers.weight, 1 / markers.program_id.map(sizes), rtol=1e-13)
        self.assertEqual(endpoints.role.value_counts().to_dict(), manifest["role_counts"])

        alias = pd.read_csv(release / "alias-audit.csv")
        atp = alias.loc[alias.complex_v_subunit]
        self.assertEqual(atp.stable_gene_id.nunique(), 15)
        eligible = pd.Series(True, index=atp.index)
        for screen in ("norman", "wessels"):
            eligible &= atp[f"{screen}_control_detection_fraction"].ge(manifest["minimum_control_detection"])
            eligible &= atp[f"{screen}_control_cpm"].ge(manifest["minimum_control_cpm"])
            eligible &= ~atp[f"{screen}_is_screen_target"]
        np.testing.assert_array_equal(eligible, atp.disposition.eq("retained"))
        selected = markers.loc[markers.stable_gene_id.isin(atp.stable_gene_id)]
        self.assertEqual(set(selected.stable_gene_id), set(atp.loc[eligible, "stable_gene_id"]))
        approved = atp.set_index("stable_gene_id").loc[selected.stable_gene_id]
        for col in ["norman_symbol", "wessels_symbol"]:
            np.testing.assert_array_equal(selected[col], approved[col])


if __name__ == "__main__":
    unittest.main()
