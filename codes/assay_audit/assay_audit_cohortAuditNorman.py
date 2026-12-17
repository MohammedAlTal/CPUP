import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from .assign_control_pools import assign_control_pools
from .cohort_audit_targets import cohort_audit_targets
from .norman_pair_inventory import norman_pair_inventory


def cohort_audit_norman(handle: h5py.File, totals: np.ndarray, frozen: Path) -> tuple:
    """Reconcile the legacy Norman metadata with frozen parent, pair and control assignments."""
    fields = ["index", "guide_identity", "gemgroup", "number_of_cells", "good_coverage"]
    cells = pd.DataFrame(handle["obs"].fields(fields)[:]).rename(columns={"index": "barcode"})
    cells["barcode"] = cells["barcode"].str.decode("utf-8")
    labels = handle["uns/guide_identity_categories"].asstr()[:]
    if (cells["guide_identity"] < 0).any() or cells["barcode"].duplicated().any():
        raise ValueError("Expected assigned Norman cells with distinct barcodes.")
    cells["guide_identity"] = labels[cells["guide_identity"]]
    cells["guide_pass"] = cells["good_coverage"] & cells["number_of_cells"].eq(1)
    cells["construct"] = cells["guide_identity"].str.split("__", n=1).str[0]
    slots = cells["construct"].str.split("_", expand=True).replace(r"^NegCtrl[0-9]+$", None, regex=True)
    cells = cells.join(cohort_audit_targets(slots))
    pairs, singles = norman_pair_inventory(cells, totals)
    expected_pairs = pd.read_csv(frozen / "pairs.csv", keep_default_na=False)
    pd.testing.assert_frame_equal(pairs, expected_pairs[pairs.columns], check_dtype=False)
    expected = pd.read_csv(frozen / "target-coverage.csv").set_index("target")["single_cells"]
    pd.testing.assert_series_equal(singles, expected.sort_index(), check_names=False, check_dtype=False)
    pools = assign_control_pools(cells, totals, seed=4480)
    manifest = json.loads((frozen / "manifest.json").read_text())
    for name, reference in manifest["control_pools"].items():
        barcodes = sorted(cells.loc[pools.eq(name), "barcode"])
        payload = "".join(barcode + "\n" for barcode in barcodes).encode()
        if hashlib.sha256(payload).hexdigest() != reference["barcode_sha256"]:
            raise ValueError(f"Norman control pool {name} differs from the frozen reference.")
    control = cells["guide_pass"] & cells["target_a"].isna()
    controls = cells.loc[control, "construct"].value_counts().to_dict()
    details = {
        "singlets": int(cells["guide_pass"].sum()),
        "controls_by_construct": controls,
        "control_pool_barcode_hashes_match": True,
        "control_pools": pools[pools.ne("")].value_counts().sort_index().to_dict(),
        "single_counts_and_pair_inventory_match": True,
        "geo_barcodes_outside_h5ad_by_count": manifest["matrix"]["n_barcodes"] - len(cells),
    }
    symbols = handle["uns/gene_symbols_categories"].asstr()[:][handle["var"]["gene_symbols"]]
    return symbols, singles, pairs, int(control.sum()), details
